import sys; sys.path[:0]=['/home/user/ed/code','/home/user/feas']
from phase import *
from feas import ops,sym
import numpy as np
@nb.njit(cache=True,fastmath=True)
def geom(A,ax,ax2,k0,H,tab,N,g):
    # A: orientation matrix already rotated to the recording angle
    n=len(H); a=np.empty(4000,np.int64);b=np.empty(4000,np.int64);Sx=np.empty(4000);Dx=np.empty(4000);Ex=np.empty(4000); m=0; dg=0.;eg=0.
    for i in range(n):
        h0,h1,h2=H[i,0],H[i,1],H[i,2]; x=A[0,0]*h0+A[0,1]*h1+A[0,2]*h2; y=A[1,0]*h0+A[1,1]*h1+A[1,2]*h2; z=A[2,0]*h0+A[2,1]*h1+A[2,2]*h2
        kx=k0[0]+x;ky=k0[1]+y;kz=k0[2]+z; S=(K*K-kx*kx-ky*ky-kz*kz)/(2*K)
        if i!=g and abs(S)>=.01: continue
        D=-(kx*(ax[1]*z-ax[2]*y)+ky*(ax[2]*x-ax[0]*z)+kz*(ax[0]*y-ax[1]*x))/K
        E=-(kx*(ax2[1]*z-ax2[2]*y)+ky*(ax2[2]*x-ax2[0]*z)+kz*(ax2[0]*y-ax2[1]*x))/K
        if i==g: dg=D; eg=E; continue
        q=tab[H[g,0]-H[i,0]+2*N[0],H[g,1]-H[i,1]+2*N[1],H[g,2]-H[i,2]+2*N[2]]
        if q<0 or m>=4000: continue
        a[m]=i;b[m]=q;Sx[m]=S;Dx[m]=D;Ex[m]=E;m+=1
    Ex[:m]-=Dx[:m]*(eg/dg)
    return dg,a[:m].copy(),b[:m].copy(),Sx[:m].copy(),Dx[:m].copy(),Ex[:m].copy()   # Ex: change of S_h per radian of tilt with the target kept on its crossing
def fitscale(y,p,sg,x,deg=2,f0=None):
    """weighted fit of y = p*exp(poly(x)); mild prior towards a constant scale"""
    A=np.vander(x/max(np.ptp(x),1e-9),deg+1); co=np.zeros(deg+1); co[-1]=np.log(max((y*p/(sg**2+(.3*p*y.sum()/p.sum())**2)).sum(),1e-9)/max((p*p/(sg**2+(.3*p*y.sum()/p.sum())**2)).sum(),1e-30)) if y.sum()>0 else 0.
    pr=np.diag([1/.7**2]*deg+[1e-6]); c0=co.copy()
    for _ in range(12):
        f=np.exp(np.clip(A@co,-60,60)); m=p*f; w=1/(sg**2+(.25*m)**2+1e-30); r=y-m; w=w/np.maximum(1,np.abs(r)*np.sqrt(w)/2); G=A*m[:,None]; H=G.T@(w[:,None]*G)+pr; d=np.linalg.solve(H,G.T@(w*r)-pr@(co-c0)); co=co+np.clip(d,-.7,.7)
        if abs(d).max()<1e-4: break
    return np.exp(np.clip(A@co,-60,60))
@nb.njit(cache=True,fastmath=True)
def dsg(A,ax,k0,h):
    q=A@h; k=k0+q; return -(k[0]*(ax[1]*q[2]-ax[2]*q[1])+k[1]*(ax[2]*q[0]-ax[0]*q[2])+k[2]*(ax[0]*q[1]-ax[1]*q[0]))/K, -0.
@nb.njit(cache=True,fastmath=True,parallel=True)
def best_paths(A,ax,ax2,k0,ci,Hf,tab,N,ui,u,ob,np_):
    n=len(ob); a=-np.ones((n,np_),np.int64);b=-np.ones((n,np_),np.int64);S_=np.zeros((n,np_));D_=np.zeros((n,np_));E_=np.zeros((n,np_))
    for j in nb.prange(n):
        g=ob[j];c=ci[j];M=A[j];r=np.zeros(np_);kk=k0[c];x1=ax[c];x2=ax2[c]
        x=M[0,0]*Hf[g,0]+M[0,1]*Hf[g,1]+M[0,2]*Hf[g,2];y=M[1,0]*Hf[g,0]+M[1,1]*Hf[g,1]+M[1,2]*Hf[g,2];z=M[2,0]*Hf[g,0]+M[2,1]*Hf[g,1]+M[2,2]*Hf[g,2]
        kx=kk[0]+x;ky=kk[1]+y;kz=kk[2]+z
        dg=-(kx*(x1[1]*z-x1[2]*y)+ky*(x1[2]*x-x1[0]*z)+kz*(x1[0]*y-x1[1]*x))/K; eg=-(kx*(x2[1]*z-x2[2]*y)+ky*(x2[2]*x-x2[0]*z)+kz*(x2[0]*y-x2[1]*x))/K
        for i in range(len(Hf)):
            x=M[0,0]*Hf[i,0]+M[0,1]*Hf[i,1]+M[0,2]*Hf[i,2];y=M[1,0]*Hf[i,0]+M[1,1]*Hf[i,1]+M[1,2]*Hf[i,2];z=M[2,0]*Hf[i,0]+M[2,1]*Hf[i,1]+M[2,2]*Hf[i,2]
            kx=kk[0]+x;ky=kk[1]+y;kz=kk[2]+z; S=(K*K-kx*kx-ky*ky-kz*kz)/(2*K)
            if i==g or abs(S)>=.01: continue
            q=tab[int(Hf[g,0]-Hf[i,0])+2*N[0],int(Hf[g,1]-Hf[i,1])+2*N[1],int(Hf[g,2]-Hf[i,2])+2*N[2]]
            if q<0 or ui[i]==ui[q] or ui[i]==ui[g] or ui[q]==ui[g]: continue
            v=u[ui[i]]**2/(abs(S)+3e-4)*u[ui[q]]**2; k=r.argmin()
            if v<=r[k]: continue
            r[k]=v;a[j,k]=i;b[j,k]=q;S_[j,k]=S; D=-(kx*(x1[1]*z-x1[2]*y)+ky*(x1[2]*x-x1[0]*z)+kz*(x1[0]*y-x1[1]*x))/K; D_[j,k]=D
            E_[j,k]=-(kx*(x2[1]*z-x2[2]*y)+ky*(x2[2]*x-x2[0]*z)+kz*(x2[0]*y-x2[1]*x))/K-D*eg/dg
    return a,b,S_,D_,E_
def prepare(crystals,cell,sg_name,dmin,comp,Biso0=8.,npath=34,tau=.24,nt=8,verbose=True,rng=None,shuffle=None,Bfix=None,nfam=None,Tgrid=(200,300,450,650,900,1200,1600,2100,2800,3800,5000,7000)):
    """crystals: list of dict(U0,axis,k0,obs[h,k,l,phi,I,sig]) -> triplet weights"""
    B,V=bmat(cell); H=hkls(B,dmin); H=H[(H!=0).any(1)]; OP=ops(sg_name); ab=np.zeros(len(H),bool)
    for R,t in OP: f_=(H@t)%1; ab|=((H@R)==H).all(1)&(np.minimum(f_,1-f_)>1e-6)
    H=H[~ab]
    hu,key,s,d=sym(H,OP); uk,uidx=np.unique(key,return_inverse=True); nu=len(uk); Hu=np.zeros((nu,3),int); Hu[uidx]=hu
    cen=np.zeros(nu,bool); off=np.zeros(nu)
    for R,t in OP: c_=((Hu@R)==-Hu).all(1)&~cen; cen|=c_; off[c_]=-(Hu[c_]@t)/2
    d=d+s*off[uidx]
    pos={}; N=np.abs(H).max(0); tab=-np.ones(2*(2*N)+1,int); tab[tuple((H+2*N).T)]=np.arange(len(H))
    O=[];AA=[]
    for ci,c in enumerate(crystals):
        o=c['obs']; h=np.rint(o[:,:3]).astype(int); ok=(np.abs(h)<=N).all(1); o=o[ok];h=h[ok]; ii=tab[tuple((h+2*N).T)]; m=ii>=0
        ax=c['axis']/np.linalg.norm(c['axis']); k0=c['k0']/np.linalg.norm(c['k0'])*K
        O.append(np.c_[np.full(m.sum(),ci),ii[m],o[m,3:6]])
        c['_ax']=ax; c['_k']=k0; t_=np.cross(k0,ax); c['_ax2']=t_/np.linalg.norm(t_)
        if 'Aobs' in c: AA.append(c['Aobs'][ok][m])   # one matrix per observation, before rotation
        else: AA.append(np.repeat((c['U0']@B)[None],m.sum(),0))
    O=np.vstack(O); AA=np.concatenate(AA); ci=O[:,0].astype(int); hi=O[:,1].astype(int); phi=O[:,2]; y=O[:,3].copy(); sg=O[:,4]; fam=uidx[hi]; n=len(O)
    # geometry
    dSg=np.zeros(n); AR=np.zeros((n,3,3)); Hf=H.astype(float)
    for j in range(n):
        c=crystals[ci[j]]; AR[j]=rotv(c['_ax'],phi[j])@AA[j]; dSg[j]=dsg(AR[j],c['_ax'],c['_k'],Hf[hi[j]])[0]
    # amplitudes: kinematic merge then two-beam extinction
    s2=(np.linalg.norm(Hu@B.T,axis=1)/2)**2
    wil=sum(k*fe(e,s2)**2 for e,k in comp.items())
    eps=sum(((Hu@R)==Hu).all(1)*1. for R,t in OP)
    nc=len(crystals); L=np.maximum(np.abs(dSg),1e-3); sc=np.ones(nc); logc=np.zeros(n); Isc=y*L; M=None
    def smooth(r,w,x):   # weighted robust scale vs angle, low-order log fit
        A=np.vander(x,3); lw=np.log(np.clip(r,1e-3,1e3)); 
        co=np.linalg.lstsq(A*np.sqrt(w)[:,None],lw*np.sqrt(w),rcond=None)[0]; return np.exp(A@co)
    J=np.bincount(fam,Isc,nu)/np.maximum(np.bincount(fam,minlength=nu),1); fs=np.ones(n)
    for it in range(6):
        for k in range(nc):
            m=ci==k; x=(phi[m]-phi[m].mean())/.6; fs[m]=fitscale(Isc[m],J[fam[m]]+1e-12,sg[m]*L[m],x)
        wj=1/((sg*L)**2+(.25*J[fam]*fs)**2+1e-30); J=np.maximum(np.bincount(fam,wj*Isc*fs,nu)/np.maximum(np.bincount(fam,wj*fs*fs,nu),1e-30),0); fs/=np.exp(np.log(fs).mean())
    cnt=np.bincount(fam,minlength=nu); good=cnt>0
    sig2=np.bincount(fam,(sg*L*fs)**2,nu)/np.maximum(np.bincount(fam,fs*fs,nu),1e-12)**2
    x=s2[good]; bi=np.clip((x/x.max()*10).astype(int),0,9); lr=np.array([np.log(max(1e-30,J[good][bi==b].sum())/(eps*wil)[good][bi==b].sum()) for b in range(10)]); xb=np.array([x[bi==b].mean() for b in range(10)])
    nb_=np.bincount(bi,minlength=10); sl,ic=np.polyfit(xb[2:],lr[2:],1,w=np.sqrt(nb_[2:])); Bw=-sl/2; Bfree=Bw
    if Bfix is not None: Bw=Bfix; ic=np.average(lr[2:]+2*Bw*xb[2:],weights=nb_[2:])
    if verbose: print('Wilson B free',round(Bfree,2),'used',round(Bw,2),'families',good.sum(),'obs',n,'mult',round(n/good.sum(),1))
    # fill weak/missing with expectation shrink
    Iabs=J/np.exp(ic); prior=eps*wil*np.exp(-2*Bw*s2); siga=sig2/np.exp(2*ic); w0=prior**2/(prior**2+siga); Iabs=np.where(good,w0*Iabs+(1-w0)*prior,0.)
    u=GAMMA*np.sqrt(np.maximum(Iabs,0))/(np.pi*V)/(2*K)
    gridS=np.linspace(-.004,.004,81); dg=gridS[1]-gridS[0]
    def gam(T): t=T*np.linspace(.1,3.5,24); w=t*np.exp(-2*t/T); return t,w/w.sum()
    Ts=np.array(Tgrid,float); Tk=np.full(nc,900.); mu=np.zeros(n)
    phs=None; chis=np.zeros(nc)
    ub=np.linspace(0,u.max()*1.5,400); curve=[]
    fg=np.linspace(-.02,.02,1601)
    for T in Ts:
        t,w=gam(T); curve.append([sum(twob(t,w,float(S),float(a)) for S in fg[::2])*(fg[2]-fg[0]) for a in ub[::8]])
    curve=np.array(curve); u8=ub[::8]
    for it in range(4):
        for k in range(nc):
            m=ci==k; x=(phi[m]-phi[m].mean())/.6; best=None
            for ti,T in enumerate(Ts):
                b=np.interp(u[fam[m]],u8,curve[ti])/L[m]; fr=fitscale(y[m],b+1e-30,sg[m],x)
                ww=1/(sg[m]**2+(.2*y[m].clip(0)+.1*np.median(b*fr))**2); chi=np.minimum(ww*(y[m]-b*fr)**2,9).sum()
                if best is None or chi<best[0]: best=(chi,T,b,fr)
            Tk[k]=best[1]; chis[k]=best[0]/m.sum(); mu[m]=best[2]*best[3]; fs[m]=best[3]
        w=1/(sg**2+(.2*mu)**2+1e-30); rat=np.bincount(fam,w*mu*y,nu)/np.maximum(np.bincount(fam,w*mu*mu,nu),1e-30)
        mult=np.clip(rat,.05,20); 
        if it<3: u=np.where(good,u*np.clip(mult,.3,3)**.5,0); 
        if it<3:   # keep Wilson absolute scale
            hi_=good&(s2>.2*s2[good].max()); f=np.sqrt((prior[hi_]).sum()/((u[hi_]*2*K*np.pi*V/GAMMA)**2).sum()); u*=f
    if verbose:
        print('thickness',Tk.astype(int),'chi',chis.round(2)); r_=np.log(np.maximum((u*2*K*np.pi*V/GAMMA)**2,1e-9)/prior)[good]; o_=np.argsort(s2[good]); print('log I/expected by resolution',[round(float(np.log(((u[good]*2*K*np.pi*V/GAMMA)**2)[g].sum()/prior[good][g].sum())),2) for g in np.array_split(o_,8)],'R',round(np.abs(y-mu).sum()/mu.sum(),3)); print('per crystal R / I ratio / scale range / cc',[(round(np.abs(y-mu)[ci==k].sum()/mu[ci==k].sum(),2),round(y[ci==k].sum()/mu[ci==k].sum(),2),'%.2g-%.2g'%(fs[ci==k].min(),fs[ci==k].max()),round(np.corrcoef(y[ci==k],mu[ci==k])[0,1],2),'L%.2g'%L[ci==k].min()) for k in range(nc)])
    keepf=np.ones(nu,bool)
    if nfam:   # only the strongest measured families (and legs), to save time
        keepf[:]=False; keepf[np.argsort(-u*np.sqrt(np.maximum(1/np.maximum(eps,1),0))*good)[:nfam]]=True; k_=keepf[fam]; ci=ci[k_];hi=hi[k_];phi=phi[k_];y=y[k_];sg=sg[k_];fam=fam[k_];mu=mu[k_];fs=fs[k_];L=L[k_];dSg=dSg[k_];AR=AR[k_]; n=len(y)
        o_=np.argsort(ci,kind='stable'); ci,hi,phi,y,sg,fam,mu,fs,L,dSg,AR=[v[o_] for v in (ci,hi,phi,y,sg,fam,mu,fs,L,dSg,AR)]
    # coefficients
    a,q,S,dS,eS=best_paths(AR,np.array([c['_ax'] for c in crystals]),np.array([c['_ax2'] for c in crystals]),np.array([c['_k'] for c in crystals]),ci,Hf,tab,N,uidx,np.where(keepf,u,0.),hi,npath)
    m_=a>=0; jj=np.repeat(np.arange(n),m_.sum(1)); pt=np.r_[0,np.cumsum(m_.sum(1))]; a=a[m_];q=q[m_];S=S[m_];dS=dS[m_];eS=eS[m_]; C=np.zeros(len(a),complex); grid=np.linspace(-.003,.003,31); x5,w5=np.polynomial.hermite_e.hermegauss(5); w5=w5/w5.sum()
    for k in range(nc):
        t,w=gam(Tk[k]); t=t[::3];w=w[::3]/w[::3].sum(); m=np.where(ci==k)[0]; i0,i1=m[0],m[-1]+1; p0,p1=pt[i0],pt[i1]; CC=np.zeros(p1-p0,complex); mos=np.radians(crystals[k].get('mos',0.)); nodes=zip(x5,w5) if mos>0 else [(0.,1.)]
        for x_,w_ in nodes:
            c_=np.zeros(p1-p0,complex); coeffs(t,w,grid,grid[1]-grid[0],dSg[i0:i1],u[fam[i0:i1]],pt[i0:i1+1]-p0,S[p0:p1]+x_*mos*eS[p0:p1],dS[p0:p1],u[uidx[a[p0:p1]]],u[uidx[q[p0:p1]]],c_); CC+=w_*c_
        C[p0:p1]=CC
    C*=fs[jj]
    # residuals, weights
    w=1/(sg**2+(.2*mu)**2+1e-30); ml=np.bincount(fam,w*mu*y,nu)/np.maximum(np.bincount(fam,w*mu*mu,nu),1e-30); mu=mu*np.clip(ml,0,20)[fam]; C*=np.clip(ml,0,20)[fam[jj]]
    e=y-mu; intv=np.bincount(jj,np.abs(C)**2,n)/2; v=sg**2+(.14*mu)**2+.3*intv+1e-30
    # rescale variance by intensity class
    cl=np.argsort(np.argsort(mu))*12//n
    for k in range(12):
        m=cl==k; z=np.median(e[m]**2/v[m])/.455; v[m]*=max(1,z)
    if shuffle is not None:
        r=np.random.default_rng(shuffle); z=e/np.sqrt(v)
        for f in np.unique(fam): m=np.where(fam==f)[0]; z[m]=z[r.permutation(m)]
        e=z*np.sqrt(v)
    w=1/(v+e*e/8); gc=fam*nc+ci; dt=1/tau**2+np.bincount(gc,w*mu*mu,nu*nc); ap=lambda z:w*(z-mu*(np.bincount(gc,w*mu*z,nu*nc)/dt)[gc])
    h_=ap(mu); g=ap(e); g-=h_*(np.bincount(fam,mu*g,nu)/np.maximum(np.bincount(fam,mu*h_,nu),1e-30))[fam]
    # combine paths with the same signed sum: triplet = phi_a + phi_q - phi_g
    fa,fq,fg_=uidx[a],uidx[q],fam[jj]; sa,sq,sG=s[a],s[q],-s[hi[jj]]; ph=2*np.pi*(d[a]+d[q]-d[hi[jj]])
    val=g[jj]*C*np.exp(1j*ph); tri=np.stack([fa,fq,fg_],1).astype(np.int64); sgn=np.stack([sa,sq,sG],1)
    o=np.argsort(tri,1); tri=np.take_along_axis(tri,o,1);sgn=np.take_along_axis(sgn,o,1); f=sgn[:,0]<0; val[f]=val[f].conj(); sgn[f]*=-1
    code=((tri[:,0]*nu+tri[:,1])*nu+tri[:,2])*4+(sgn[:,1]>0)*2+(sgn[:,2]>0); uc,ix,inv=np.unique(code,return_index=True,return_inverse=True)
    W=np.zeros(len(uc),complex); np.add.at(W,inv,val); tri=tri[ix];sgn=sgn[ix]
    pw=np.zeros(len(uc)); np.add.at(pw,inv,np.abs(C)**2/v[jj])
    Fo=u*2*K*np.pi*V/GAMMA
    OB=dict(fa=fa,fq=fq,fg=fg_,sa=sa,sq=sq,sG=sG,ph=ph,C=C,jj=jj,e=e,v=v,w=w,mu=mu,g=g,ci=ci,fam=fam,AR=AR,hi=hi,fs=fs,L=L,dSg=dSg,S=S)
    return dict(Hu=Hu,F=Fo,tri=tri,sgn=sgn,W=W,pw=pw,cen=cen,nu=nu,good=good,T=Tk,H=H,uidx=uidx,s=s,d=d,u=u,k0s=np.array([c['_k'] for c in crystals]),axs=np.array([c['_ax'] for c in crystals]),ax2s=np.array([c['_ax2'] for c in crystals]),mos=np.array([c.get('mos',0.) for c in crystals]),V=V,B=B,key=uk,off=off,OB=OB)
def adjacency(P):
    nu=P['nu'];t=P['tri'];s=P['sgn'];A=np.arange(len(t)); rows=np.concatenate([np.stack([t[:,i],A,t[:,(i+1)%3],t[:,(i+2)%3],s[:,i],s[:,(i+1)%3],s[:,(i+2)%3]],1) for i in range(3)])
    rows=rows[np.argsort(rows[:,0],kind='stable')]; ptr=np.searchsorted(rows[:,0],np.arange(nu+1)); return ptr,rows[:,1:4].astype(np.int64),rows[:,4:7].astype(np.float64)
def ordering(P,nmax):
    """peel off the weakest-coupled reflection repeatedly"""
    import heapq
    ptr,tri,_=adjacency(P); pw=P['pw']; nu=P['nu']; tot=np.array([pw[tri[ptr[i]:ptr[i+1],0]].sum() for i in range(nu)]); al=np.ones(nu,bool); ta=np.ones(len(pw),bool); hp=[(tot[i],i) for i in range(nu)]; heapq.heapify(hp); out=[]
    while hp:
        v,i=heapq.heappop(hp)
        if not al[i] or v>tot[i]+1e-12: 
            continue
        al[i]=False; out.append(i)
        for q in range(ptr[i],ptr[i+1]):
            a,j,k=tri[q]
            if ta[a]:
                ta[a]=False
                for m in (j,k):
                    if al[m]: tot[m]-=pw[a]; heapq.heappush(hp,(tot[m],m))
    return np.array(out[::-1])[:nmax]
def score(P,phi,sel):
    ins=np.zeros(P['nu'],bool); ins[sel]=True; t=P['tri']; m=ins[t].all(1); return (P['W'][m]*np.exp(1j*(P['sgn'][m]*phi[t[m]]).sum(1))).real.sum()
def cc(H,X,Y,mult=None,ref=None,shift=None):
    """best map correlation over P21 origins (x,z in {0,1/2}, y free); returns cc, shift"""
    best=(-9,None); ys=np.linspace(0,1,361)[:-1]; ref=np.ones(len(H),bool) if ref is None else ref; n=np.sqrt((abs(X)**2).sum()*(abs(Y)**2).sum())
    if shift is None:
        for a in (0,.5):
            for c in (0,.5):
                z=X*Y.conj()*np.exp(2j*np.pi*(H[:,0]*a+H[:,2]*c)); v=(z[ref,None]*np.exp(2j*np.pi*np.outer(H[ref,1],ys))).sum(0).real; i=v.argmax()
                if v[i]>best[0]: best=(v[i],(a,ys[i],c))
        shift=best[1]
    z=X*Y.conj()*np.exp(2j*np.pi*(H@np.array(shift))); return z.real.sum()/n,shift
def search(P,nref,starts,seed,sweeps=1500,procs=4):
    from multiprocessing import get_context
    order=ordering(P,nref); ptr,tri,sg=adjacency(P); W=P['W']; 
    loc=np.array([np.abs(W[tri[ptr[i]:ptr[i+1],0]]).max(initial=0) for i in order[:max(8,nref//4)]]); Ts=float(np.median(loc))*3
    args=[(P,order,ptr,tri,sg,W,Ts,nref,sweeps,seed+i) for i in range(starts)]
    with get_context('fork').Pool(procs) as p: R=p.map(_one,args,chunksize=2)
    R.sort(key=lambda r:-r[0]); return order,R
def _one(a):
    P,order,ptr,tri,sg,W,Ts,nref,sweeps,seed=a
    phi=anneal(P['nu'],P['cen'],np.zeros(P['nu']),ptr,tri,sg,W,order,np.array([nref//4,nref//2,nref]),sweeps,seed,Ts); return score(P,phi,order),phi

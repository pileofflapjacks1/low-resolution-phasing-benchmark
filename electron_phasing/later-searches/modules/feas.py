"""feas.py : feasibility simulation for any cell and symmetry.
Real geometry (random orientations, rotation sweeps), three-beam coefficients from a known model, measurement noise
as seen in our crambin data, modulation scale kappa calibrated so that crambin behaves as measured."""
import sys; sys.path[:0]=['/home/user/ed/code','/home/user/ed/authors/SSpence-main']
import numpy as np,numba as nb,pickle
from phase import coeffs,twob
from dyn import bmat,fe,rotv,EF
EF.setdefault('CA',([0.8,1.6,2.8,2.6,2.1],[.4,3.0,14.,45.,110.]))
I3=np.eye(3,dtype=int)
def ops(sg):
    if sg=='P1': return [(I3,np.zeros(3))]
    if sg=='P21': return [(I3,np.zeros(3)),(np.diag([-1,1,-1]),np.array([0,.5,0]))]
    if sg=='P212121': return [(I3,np.zeros(3)),(np.diag([-1,-1,1]),np.array([.5,0,.5])),(np.diag([-1,1,-1]),np.array([0,.5,.5])),(np.diag([1,-1,-1]),np.array([.5,.5,0]))]
    if sg=='P43212':
        s=['x,y,z','-x,-y,z+1/2','-y+1/2,x+1/2,z+3/4','y+1/2,-x+1/2,z+1/4','-x+1/2,y+1/2,-z+3/4','x+1/2,-y+1/2,-z+1/4','y,x,-z','-y,-x,-z+1/2']; out=[]
        for l in s:
            R=np.zeros((3,3),int);t=np.zeros(3)
            for i,p in enumerate(l.split(',')):
                import re
                for sgn,a in re.findall(r'([+-]?)([xyz])',p): R[i,'xyz'.index(a)]=-1 if sgn=='-' else 1
                m=re.search(r'(\d)/(\d)',p); t[i]=int(m[1])/int(m[2]) if m else 0
            out.append((R,t))
        return out
def sym(H,O):
    """phi(H)=s*phi(u)+2 pi d"""
    c=[(H@R,1,-(H@t)) for R,t in O]+[(-(H@R),-1,-(H@t)) for R,t in O]
    k=np.stack([((a[:,0]+200)*400+a[:,1]+200)*400+a[:,2]+200 for a,_,_ in c]); w=k.argmax(0);n=np.arange(len(H)); hu=np.stack([a for a,_,_ in c])[w,n]; s=np.array([x for _,x,_ in c])[w]; d=np.stack([x for _,_,x in c])[w,n]
    return hu,k[w,n],s,d
class Crystal:
    def __init__(z,pdb,sg,dmin,kV,d_obs=None):
        L=[l for l in open(pdb)]; cr=[l for l in L if l[:6]=='CRYST1'][0]; z.cell=[float(x) for x in cr.split()[1:7]]; z.B,z.V=bmat(z.cell); z.O=ops(sg)
        x=[];e=[];o=[];b=[]
        for l in L:
            if l[:6] in('ATOM  ','HETATM') and l[76:78].strip() in('C','N','O','S','CA') : x.append([float(l[30+8*i:38+8*i]) for i in range(3)]);e.append(l[76:78].strip());o.append(float(l[54:60]));b.append(float(l[60:66]))
            if l[:6]=='ENDMDL': break
        x=np.array(x)@z.B;e=np.array(e);o=np.array(o);b=np.array(b)
        z.K={200:1/.02508,300:1/.01969}[kV]; z.G=1+kV/511.
        B=z.B;q=1/dmin; n=[int(q*z.cell[i])+1 for i in range(3)]; H=np.stack(np.meshgrid(*[np.arange(-m,m+1) for m in n],indexing='ij'),-1).reshape(-1,3); H=H[np.linalg.norm(H@B.T,axis=1)<=q]
        hu,key,s,d=sym(H,z.O); uk,ui=np.unique(key,return_inverse=True); nu=len(uk); Hu=np.zeros((nu,3),int);Hu[ui]=hu; s2=(np.linalg.norm(Hu@B.T,axis=1)/2)**2; F=np.zeros(nu,complex)
        ff={k:fe(k,s2) for k in set(e)}
        for R,t in z.O:
            y=x@R.T+t
            for i in range(0,len(y),40):
                j=slice(i,i+40); F+=(np.array([ff[k] for k in e[j]]).T*o[j]*np.exp(-np.outer(s2,b[j]))*np.exp(-2j*np.pi*(Hu@y[j].T))).sum(1)
        ab=abs(F)<1e-3*np.median(abs(F)); z.keep=~ab; m=z.keep[ui]; z.H=H[m];z.s=s[m];z.d=d[m];z.ui=ui[m]; z.Hu=Hu;z.F=F;z.nu=nu
        # centric reflections: allowed phase line, phases redefined so that they are 0 or pi
        z.cen=np.zeros(nu,bool); off=np.zeros(nu)
        for R,t in z.O: c=((Hu@R)==-Hu).all(1)&~z.cen; z.cen|=c; off[c]=-(Hu[c]@t)/2
        z.phi=np.angle(F)-2*np.pi*off; z.d=z.d+z.s*off[z.ui]
        z.off=off
        if z.cen.any(): assert abs(np.sin(z.phi[z.cen&z.keep])).max()<1e-2,abs(np.sin(z.phi[z.cen&z.keep])).max()
        z.N=np.abs(z.H).max(0); z.tab=-np.ones(4*z.N+1,int); z.tab[tuple((z.H+2*z.N).T)]=np.arange(len(z.H)); z.u=z.G*abs(F)/(np.pi*z.V)/(2*z.K); z.Q=z.H@B.T; z.q=np.linalg.norm(z.Q,axis=1); z.zero=int(np.where((z.H==0).all(1))[0][0]) if (z.H==0).all(1).any() else -1
@nb.njit(cache=True,fastmath=True,parallel=True)
def paths(Q,H,tab,N,ui,u,K,ob,ph,R0,np_):
    """for each observation: strongest paths. Q0 rows already crystal-rotated; rotation axis = x, beam along z"""
    n=len(ob); A=-np.ones((n,np_),np.int64);Bq=-np.ones((n,np_),np.int64);S=np.zeros((n,np_));D=np.zeros((n,np_)); dg=np.zeros(n)
    for j in nb.prange(n):
        c=np.cos(ph[j]);s=np.sin(ph[j]); g=ob[j]; r=np.zeros(np_)
        for i in range(len(Q)):
            x=Q[i,0];y=c*Q[i,1]-s*Q[i,2];z=s*Q[i,1]+c*Q[i,2]; Si=-(x*x+y*y+z*z+2*K*z)/(2*K)
            if i==g: dg[j]=-y; continue        # dS/dphi = -dz/dphi = -y
            if abs(Si)>.01: continue
            if H[i,0]==0 and H[i,1]==0 and H[i,2]==0: continue
            a0=H[g,0]-H[i,0]+2*N[0];a1=H[g,1]-H[i,1]+2*N[1];a2=H[g,2]-H[i,2]+2*N[2]
            q=tab[a0,a1,a2]
            if q<0: continue
            if ui[i]==ui[q] or ui[i]==ui[g] or ui[q]==ui[g]: continue
            v=u[ui[i]]**2/(abs(Si)+3e-4)*u[ui[q]]**2; k=r.argmin()
            if v>r[k]: r[k]=v;A[j,k]=i;Bq[j,k]=q;S[j,k]=Si;D[j,k]=-y
    return A,Bq,S,D,dg
def sweep_obs(z,r,deg,dobs):
    q=r.normal(size=4);q/=np.linalg.norm(q);w,x,y,t=q; R=np.array([[1-2*(y*y+t*t),2*(x*y-t*w),2*(x*t+y*w)],[2*(x*y+t*w),1-2*(x*x+t*t),2*(y*t-x*w)],[2*(x*t-y*w),2*(y*t+x*w),1-2*(x*x+y*y)]]); Q=z.Q@R.T
    rho=np.hypot(Q[:,1],Q[:,2]); tgt=-(z.q**2)/(2*z.K); ok=(z.q<=1/dobs)&(z.q>.03)&(abs(tgt)<rho*.98); a0=np.arctan2(Q[:,1],Q[:,2]); O=[];PH=[]    # z(phi)=rho cos(a0-phi)
    st=r.uniform(-60,60-deg); lo,hi=np.radians(st),np.radians(st+deg)
    for sg in (1,-1):
        p=a0-sg*np.arccos(np.clip(tgt/np.maximum(rho,1e-9),-1,1)); p=(p+np.pi)%(2*np.pi)-np.pi; m=ok&(p>lo)&(p<hi); O.append(np.where(m)[0]);PH.append(p[m])
    return Q,np.concatenate(O),np.concatenate(PH)
def simulate(z,ncr,deg,dobs,kappa,seed,frac=1.,a=.15,b=.11,npath=34,shuffle=False,fams=None,nmul=1.):
    r=np.random.default_rng(seed); tr=[];sg_=[];val=[];pw=[]; rec=[]; nobs=0
    for c in range(ncr):
        Q,ob,ph=sweep_obs(z,r,deg,dobs); 
        if fams is not None: m=fams[z.ui[ob]]; ob=ob[m];ph=ph[m]
        if frac<1: m=r.random(len(ob))<frac; ob=ob[m];ph=ph[m]
        A,Bq,S,D,dg=paths(Q,z.H,z.tab,z.N,z.ui,z.u,z.K,ob,ph,None,npath); m=abs(dg)>.06; ob=ob[m];A=A[m];Bq=Bq[m];S=S[m];D=D[m];dg=dg[m]; n=len(ob)
        T=r.uniform(700,2200); t=T*np.linspace(.1,3.5,24); w=t*np.exp(-2*t/T); t=t[::3];w=w[::3]/w[::3].sum(); grid=np.linspace(-.003,.003,31)
        k=A>=0
        if fams is not None: k&=fams[z.ui[A]]&fams[z.ui[Bq]]
        pt=np.r_[0,np.cumsum(k.sum(1))]; aa=A[k];qq=Bq[k]; C=np.zeros(len(aa),complex); mu=coeffs(t,w,grid,grid[1]-grid[0],dg,z.u[z.ui[ob]],pt,S[k],D[k],z.u[z.ui[aa]],z.u[z.ui[qq]],C)
        jj=np.repeat(np.arange(n),k.sum(1)); g=ob[jj]; P0=2*np.pi*(z.d[aa]+z.d[qq]-z.d[g]); tri=np.stack([z.ui[aa],z.ui[qq],z.ui[g]],1); sgn=np.stack([z.s[aa],z.s[qq],-z.s[g]],1)
        th=(sgn*z.phi[tri]).sum(1)+P0; m_=np.bincount(jj,(C*np.exp(1j*th)).real,n); s=nmul*np.sqrt((a*mu)**2+(b*mu.mean())**2)
        rec.append((z.ui[ob],mu,m_,s,jj+nobs,C,P0,tri,sgn)); nobs+=n
    fam=np.concatenate([x[0] for x in rec]);mu=np.concatenate([x[1] for x in rec]);m_=np.concatenate([x[2] for x in rec]);s=np.concatenate([x[3] for x in rec]);jj=np.concatenate([x[4] for x in rec]);C=np.concatenate([x[5] for x in rec]);P0=np.concatenate([x[6] for x in rec]);tri=np.vstack([x[7] for x in rec]);sgn=np.vstack([x[8] for x in rec])
    e=kappa*m_*(0 if shuffle else 1)+s*r.normal(size=nobs); w=1/(s**2+.3*np.bincount(jj,abs(C)**2,nobs)/2); w=1/(1/w+e*e/8); den=np.bincount(fam,w*mu*mu,z.nu); e=e-mu*(np.bincount(fam,w*mu*e,z.nu)/np.maximum(den,1e-30))[fam]; lev=1-w*mu*mu/den[fam]
    v=(w*e)[jj]*C*np.exp(1j*P0); o=np.argsort(tri,1);tri=np.take_along_axis(tri,o,1);sgn=np.take_along_axis(sgn,o,1);f=sgn[:,0]<0;v[f]=v[f].conj();sgn[f]*=-1
    code=((tri[:,0].astype(np.int64)*z.nu+tri[:,1])*z.nu+tri[:,2])*4+(sgn[:,1]>0)*2+(sgn[:,2]>0); _,ix,inv=np.unique(code,return_index=True,return_inverse=True); W=np.zeros(len(ix),complex);np.add.at(W,inv,v);pw=np.zeros(len(ix));np.add.at(pw,inv,abs(C)**2*w[jj])
    mult=np.bincount(fam,minlength=z.nu); 
    return dict(Hu=z.Hu,F=abs(z.F),tri=tri[ix],sgn=sgn[ix],W=W,pw=pw,cen=z.cen,nu=z.nu,mult=mult,nobs=nobs,info=np.bincount(fam[jj],abs(C)**2*w[jj]*lev[jj]/2,z.nu),B=z.B)
def zscore(P,phi,o):
    i=np.zeros(P['nu'],bool);i[o]=True;m=i[P['tri']].all(1);W=P['W'][m]; q=(W*np.exp(1j*(P['sgn'][m]*phi[P['tri'][m]]).sum(1))).real.sum(); return q/np.sqrt((abs(W)**2).sum()/2),m.sum()

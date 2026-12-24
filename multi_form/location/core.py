import sys,time,io,contextlib; import numpy as np; from forms import *; from scipy.ndimage import gaussian_filter; from scipy.interpolate import RegularGridInterpolator as RGI
def ball(r,sp): m=np.arange(-int(r/sp)-1,int(r/sp)+2)*sp; X=np.stack(np.meshgrid(m,m,m,indexing='ij'),-1).reshape(-1,3); return X[(X**2).sum(1)<=r*r]
def outline(xyz,vol,fw,sp):
    half=38; st=1.; ax=np.arange(-half,half+st/2,st); g=np.zeros((len(ax),)*3); np.add.at(g,tuple(np.rint((xyz+half)/st).astype(int).T),1); g=gaussian_filter(g,fw/2.3548/st)
    m=np.arange(-int(half/sp),int(half/sp)+1)*sp; X=np.stack(np.meshgrid(m,m,m,indexing='ij'),-1).reshape(-1,3); v=RGI((ax,)*3,g,bounds_error=False,fill_value=0)(X); return X[np.argsort(-v)[:int(vol/sp**3)]]
class Set:
    def __init__(s,names,ref,rotfile,src,dmin=3.0):
        with contextlib.redirect_stdout(io.StringIO()): s.F,s.xyz=load(names,ref,dmin)
        z=np.load(rotfile); s.names=names; s.n=len(names); s.Q=[z[n] for n in names]; F=s.F
        alls=np.concatenate([f['s2'] for f in F]); ed=np.quantile(alls,np.linspace(0,1,13)); ed[0]=0; L=[]
        for f in F:
            I=f['I'] if src=='M' else abs(f['own'])**2; f['I_']=I; b=np.clip(np.digitize(f['s2'],ed)-1,0,11); m=np.array([(I/f['eps'])[b==j].mean() if (b==j).sum()>8 else np.nan for j in range(12)])/f['nsym']; L.append((np.log(m),np.array([f['s2'][b==j].mean() if (b==j).any() else np.nan for j in range(12)])))
        prof=np.nanmean([l-np.nanmean(l[5:]) for l,_ in L],0); s.prof=prof; xs=np.nanmean([x for _,x in L],0)
        for f,(l,x) in zip(F,L):
            g=np.isfinite(l); f['b']=np.sqrt(f['I_']*np.exp(np.interp(f['s2'],xs[g],(prof-l)[g])))*f['W']*np.sqrt(f['ncen'])*np.exp(4*f['s2']); f['ax']=s.free(f); f['org']=s.origins(f)
        s.trueO=F[0]['R'] # facing in the frame of form 0, scoring only
    def free(s,f): # directions along which the origin is arbitrary
        M=np.mean([r for r,_ in f['ops']],0); return [a for a in range(3) if np.allclose(M[a,a],1)]
    def origins(s,f): 
        o=[]
        for x in np.ndindex(2,2,2):
            x=np.array(x)/2
            if any(x[a] for a in f['ax']): continue
            ok=True
            for r,_ in f['ops']:
                d=(r-np.eye(3))@x
                if not any(np.allclose((d-t+1e-9)%1,0,atol=1e-6) for q,t in f['ops'] if np.allclose(q,np.eye(3))): ok=False
            if ok: o.append(x)
        return o
    def truet(s,i):
        f=s.F[i]; M=f['orth']; return max(((M@r@f['fr'],M@(r@f['fr']@f['t']+t)) for r,t in f['ops']),key=lambda q:np.trace((s.Q[i]@s.trueO).T@(q[0]@f['R'])))[1]
class Res:
    def __init__(s,S,d,X,O=None):
        s.S=S; s.d=d; s.X=X; O=np.eye(3) if O is None else O; s.H=[];s.b=[];s.term=[];s.tr=[]
        for f,Q in zip(S.F,S.Q):
            k=f['s2']<=1/d**2+1e-9; H=f['H'][k]; s.H.append(H); s.b.append(f['b'][k].astype(np.float32)); s.tr.append(f['own'][k]); Y=X@(Q@O).T@f['fr'].T; w=f['W'][k]
            s.term.append([(w[:,None]*np.exp(2j*np.pi*((H@r)@Y.T+(H@t)[:,None]))).astype(np.complex64) for r,t in f['ops']])
    def T(s,i,t):
        f=s.S.F[i]; u=f['fr']@t; o=0
        for (r,_),A in zip(f['ops'],s.term[i]): o=o+A*np.exp(2j*np.pi*(s.H[i]@(r@u)))[:,None].astype(np.complex64)
        return o
    def solve(s,ts,use,rng,ns=12,ni=120,nf=25):
        T=np.concatenate([s.T(i,ts[i]) for i in use]); A=np.concatenate([T.real,T.imag]); b=np.concatenate([s.b[i] for i in use]); b=(b/np.sqrt((b*b).mean()))[:,None]; N=len(b)
        if A.shape[0]<A.shape[1]: ev,U=np.linalg.eigh(A@A.T); k=ev>ev[-1]*1e-3; Q=U[:,k]; C=(A.T@Q)/ev[k]
        else: ev,V=np.linalg.eigh(A.T@A); k=ev>ev[-1]*1e-3; C=V[:,k]/np.sqrt(ev[k]); Q=A@C
        def PA(x): q=b/(np.sqrt(x[:N]**2+x[N:]**2)+1e-9); return np.concatenate([x[:N]*q,x[N:]*q])
        ph=2*np.pi*rng.random((N,ns)); x=np.concatenate([b*np.cos(ph),b*np.sin(ph)]).astype(np.float32); x=Q@(Q.T@x)
        for _ in range(ni): a=PA(x); x=x+.5*(Q@(Q.T@(2*a-x))-a)
        x=PA(x)
        for _ in range(nf): c=Q.T@x; y=Q@c; x=PA(y)
        a=np.sqrt(y[:N]**2+y[N:]**2); k=(a*b).sum(0)/(a*a).sum(0); s.rank=Q.shape[1]; return abs(k*a-b).sum(0)/b.sum(),C@c,y[:N]+1j*y[N:]
    def err(s,u,use):
        """phase error over forms in use, allowing overall sign and permitted origins"""
        tot=np.zeros(2); per=[]; o=0; B=0
        for i in use:
            H,b,f=s.H[i],s.b[i],s.S.F[i]; v=u[o:o+len(b)]; o+=len(b); dph=np.angle(v/s.tr[i]); e=[]
            for sg in(0,np.pi):
                sh=[np.zeros(3)] if not f['ax'] else []
                if f['ax']:
                    g=np.arange(0,1,1/(20 if len(f['ax'])==3 else 48)); G=np.zeros((len(g)**len(f['ax']),3)); G[:,f['ax']]=np.stack(np.meshgrid(*[g]*len(f['ax']),indexing='ij'),-1).reshape(-1,len(f['ax']))
                    for q in f['org']: c=((b*np.exp(1j*(dph+sg)))@np.exp(2j*np.pi*H@(G+q).T)).real; sh+=[G[j]+q for j in np.argsort(-c)[:3]]
                else: sh=f['org']
                e.append(min((b*abs(np.angle(np.exp(1j*(dph+sg+2*np.pi*(H@q)))))).sum() for q in sh))
            tot+=e; B+=b.sum(); per.append(np.degrees(np.array(e)/b.sum()))
        j=np.argmin(tot); return np.degrees(tot[j]/B),[int(p[j]) for p in per]
    def tf(s,i,rho,cand):
        f=s.S.F[i]; U=cand@f['fr'].T; F=0
        for (r,_),A in zip(f['ops'],s.term[i]): F=F+(A@rho)[None,:]*np.exp(2j*np.pi*(U@(s.H[i]@r).T)).astype(np.complex64)
        a=abs(F); b=s.b[i]; a=a-a.mean(1,keepdims=True); b=b-b.mean(); return (a@b)/np.sqrt((a*a).sum(1)*(b*b).sum()+1e-20)

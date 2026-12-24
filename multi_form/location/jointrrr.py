from core import *; import pack; from multiprocessing import Pool
def cands(S,O,h,lim,Xp):
    out=[]
    for f,Q in zip(S.F,S.Q):
        p=pack.Form(f); g=p.T/p.dim; ov=p.overlap(Xp@(Q@O).T)[0] if len(f['ops'])>1 else np.zeros(len(g)); step=np.maximum(1,np.rint(h/(np.array(f['cell'].parameters[:3])/p.dim)).astype(int)); k=(p.T%step==0).all(1)&(ov<=lim)
        for a in f['ax']: k&=p.T[:,a]==0
        T=p.T[k]; seen=set(); keep=[]
        for x in T:
            c=min(tuple(((x+np.rint(o*p.dim).astype(int))%p.dim).tolist()) for o in f['org'])
            if c not in seen: seen.add(c); keep.append(x)
        out.append((np.array(keep)/p.dim)@f['orth'].T)
    return out
class J:
    def __init__(s,S,d,O,use,h=2.6,lim=.08,vol=22100):
        s.r=Res(S,d,outline(S.xyz,vol,20,d/2),O); s.use=use; s.S=S; s.C=cands(S,O,h,lim,outline(S.xyz,17500,20,1.5)); r=s.r
        s.E=[[np.exp(2j*np.pi*((c@S.F[i]['fr'].T)@(r.H[i]@R).T)).astype(np.complex64) for R,_ in S.F[i]['ops']] for i,c in enumerate(s.C)]
        s.M={i:np.stack(r.term[i]) for i in use}  # ops x refl x pts
        sc=np.sqrt(np.mean(np.concatenate([r.b[i] for i in use])**2)); s.b={i:r.b[i]/sc for i in use}
    def Tn(s,i,j): return np.einsum('oh,ohp->hp',np.stack([e[j] for e in s.E[i]]),s.M[i])
    def ls(s,T,y,lam=3e-3):
        G=0;c=0
        for i in s.use: G=G+s.G[i]; c=c+(T[i].real.T@y[i].real+T[i].imag.T@y[i].imag)
        G=G+np.eye(len(G),dtype=np.float32)*lam*np.trace(G)/len(G)*10; return np.linalg.solve(G,c)
    def upd(s,T,i,j): T[i]=s.Tn(i,j); s.G[i]=T[i].real.T@T[i].real+T[i].imag.T@T[i].imag
    def run(s,seed,ni=400,beta=.6,start=None,sweeps=2):
        rng=np.random.default_rng(seed); use=s.use; js={i:(rng.integers(len(s.C[i])) if start is None else start[i]) for i in use}; T={}; s.G={}
        for i in use: s.upd(T,i,js[i])
        x={i:s.b[i]*np.exp(2j*np.pi*rng.random(len(s.b[i]))) for i in use}; best=(9,None); hist=[]
        for it in range(ni):
            a={i:x[i]*s.b[i]/(abs(x[i])+1e-9) for i in use}; y={i:2*a[i]-x[i] for i in use}
            for sw in range(sweeps):
                rho=s.ls(T,y); ch=0
                for i in use:
                    if len(s.C[i])<2: continue
                    F=0
                    for e,m in zip(s.E[i],s.M[i]): F=F+e*(m@rho)[None,:]
                    q=(abs(F)**2).sum(1)-2*(F@np.conj(y[i])).real; j=int(np.argmin(q))
                    if j!=js[i]: js[i]=j; s.upd(T,i,j); ch+=1
                if ch==0: break
            rho=s.ls(T,y); p={i:T[i]@rho for i in use}; R=sum(abs(abs(p[i])-s.b[i]).sum() for i in use)/sum(s.b[i].sum() for i in use); hist.append((R,ch))
            if R<best[0]: best=(R,dict(js))
            for i in use: x[i]=x[i]+beta*(p[i]-a[i])
        return best,js,hist
    def dist(s,js):
        out={}
        for i in s.use:
            f=s.S.F[i]; t=s.C[i][js[i]]@f['fr'].T; g=s.S.truet(i)@f['fr'].T; v=[]
            for o in f['org']:
                d=(t-g+o+.5)%1-.5
                for a in f['ax']: d[a]=0
                v.append(np.linalg.norm(f['orth']@d))
            out[s.S.names[i]]=round(float(min(v)),1)
        return out
    def nearest(s): 
        o={}
        for i in s.use: o[i]=int(np.argmin([list(s.dist({**{k:0 for k in s.use},i:j}).values())[s.use.index(i)] for j in range(len(s.C[i]))]))
        return o

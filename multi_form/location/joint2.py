from jointrrr import *
class K(J):
    """as J, but each centre is re-chosen against the density fitted to the OTHER forms, with annealed randomness"""
    def run2(s,seed,ni=600,beta=.6,start=None,every=4,T0=.02,T1=.002):
        rng=np.random.default_rng(seed); use=s.use; js={i:(rng.integers(len(s.C[i])) if start is None or start.get(i) is None else start[i]) for i in use}; T={}; s.G={}
        for i in use: s.upd(T,i,js[i])
        x={i:s.b[i]*np.exp(2j*np.pi*rng.random(len(s.b[i]))) for i in use}; best=(9,None); mv=[i for i in use if len(s.C[i])>1]; nc=0
        for it in range(ni):
            a={i:x[i]*s.b[i]/(abs(x[i])+1e-9) for i in use}; y={i:2*a[i]-x[i] for i in use}
            if it%every==0 and it>10:
                i=mv[rng.integers(len(mv))]; tmp=T0*(T1/T0)**(it/ni); oth=[k for k in use if k!=i]; keep=s.use; s.use=oth; rho=s.ls(T,a,1e-2); s.use=keep; F=0
                for e,m in zip(s.E[i],s.M[i]): F=F+e*(m@rho)[None,:]
                A=abs(F); b=s.b[i]; q=(A@b)/np.sqrt((A*A).sum(1)*(b*b).sum()); q=(q-q.max())/tmp; p=np.exp(q); j=int(rng.choice(len(p),p=p/p.sum()))
                if j!=js[i]:
                    # new centre: give that form the phases implied by the others
                    js[i]=j; s.upd(T,i,j); nc+=1; x[i]=b*np.exp(1j*np.angle(F[j])); a[i]=x[i]; y[i]=x[i]
            rho=s.ls(T,y); p={i:T[i]@rho for i in use}; R=sum(abs(abs(p[i])-s.b[i]).sum() for i in use)/sum(s.b[i].sum() for i in use)
            if it>ni//2 and R<best[0]: best=(R,dict(js))
            for i in use: x[i]=x[i]+beta*(p[i]-a[i])
        return best,js,nc
N='4lzt,1ps5,2pc2,193l,8dz7,1aki,2fbb'.split(',')
def job(a):
    d,use,seed,ok=a; S=Set(N,'193l','rot_lyso9.npz','S3'); j=K(S,d,S.trueO,use); t=time.time(); nr=j.nearest(); b,js,nc=j.run2(seed,1200,start={i:(nr[i] if i in ok else None) for i in use})
    pol=lambda q:j.r.solve([j.C[i][q[i]] if i in use else None for i in range(S.n)],use,np.random.default_rng(0),24)[0].min()
    return d,use,seed,ok,pol(js),pol(nr),j.dist(js),nc,time.time()-t
if __name__=='__main__':
    al=list(range(7)); jobs=[(d,al,s,ok) for d in (10,8) for ok in ([1,2,3,4,5,6],[1,2,3,5,6],[3,5,6],[3,6],[1,3],[]) for s in (1,2)]
    with Pool(4) as p:
        for r in p.imap(job,jobs): print('%g A seed %d started right: %s | polished %.3f (true centres %.3f) | centre errors %s | moves %d %.0fs'%(r[0],r[2],[N[i] for i in r[3]],r[4],r[5],list(r[6].values()),r[7],r[8]),flush=True)

"""Ambiguity margin, stronger search (basin hopping, true structure excluded).
usage: margin2.py N hops chains dmin_frac_flag(0/1)"""
import numpy as np, sys, itertools
from margin import refl, calc, lm, Rf
def mind(X):
    D=X[:,None,:]-X[None,:,:]; D-=np.round(D); d=np.sqrt((D**2).sum(-1)); np.fill_diagonal(d,9); return d.min()
def randstruct(rng,N,dm):
    if dm==0: return rng.random((N,3))
    X=[rng.random(3)]
    while len(X)<N:
        p=rng.random(3); D=np.array(X)-p; D-=np.round(D)
        if np.sqrt((D**2).sum(1)).min()>dm: X.append(p)
    return np.array(X)
def run(N,rho,seed,hops,chains,dm):
    rng=np.random.default_rng(1000*N+seed)
    M=int(round(rho*3*(N-1))); Hall=refl(4*M+60); H=Hall[:M]; Hx=Hall[M:]
    Xt=randstruct(rng,N,dm); Ft,_=calc(H,Xt); Ftx,_=calc(Hx,Xt); Iobs=abs(Ft)**2
    def ev(X):
        X,c=lm(H,Iobs,X,iters=80); F,_=calc(H,X); Fx,_=calc(Hx,X)
        return X,Rf(F,Ft),Rf(Fx,Ftx)
    best=9; truth=0; tot=0
    for ch in range(chains):
        X,R,Rx=ev(randstruct(rng,N,dm)); cur=9 if Rx<0.05 else R; Xc=X
        for hp in range(hops):
            Xp=Xc.copy(); k=rng.integers(1,3)
            for j in rng.choice(N,k,replace=False): Xp[j]=rng.random(3)
            Xp,R,Rx=ev(Xp); tot+=1
            if Rx<0.05: truth+=1; continue
            if dm and mind(Xp)<0.85*dm: continue
            if R<cur or rng.random()<np.exp(-(R-cur)/0.01): Xc,cur=Xp,R
            best=min(best,R)
    return M,best,truth,tot
if __name__=="__main__":
    N=int(sys.argv[1]); hops=int(sys.argv[2]); chains=int(sys.argv[3]); flag=int(sys.argv[4])
    dm=1.2/(18.0*N)**(1/3) if flag else 0
    for rho in [1.2,1.5,2.0,2.5,3.0,4.0]:
        out=[run(N,rho,sd,hops,chains,dm) for sd in range(2)]
        print(N,rho,"M",out[0][0],"bestwrongR",["%.4f"%o[1] for o in out],"truth_hits",[o[2] for o in out],"of",out[0][3],flush=True)

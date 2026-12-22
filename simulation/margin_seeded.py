"""Ambiguity margin with truth-seeded search. usage: margin3.py N seed
Prints one line per rho: N seed rho M best_R source(seed1/seed2/hop/rand) truth_hits"""
import numpy as np, sys
from margin import refl, calc, lm, Rf
RHOS=[1.5,2.0,3.0,4.0]
def run(N,rho,seed):
    rng=np.random.default_rng(100000*N+seed)
    M=int(round(rho*3*(N-1))); Hall=refl(4*M+60); H=Hall[:M]; Hx=Hall[M:]
    Xt=rng.random((N,3)); Ft,_=calc(H,Xt); Ftx,_=calc(Hx,Xt); Iobs=abs(Ft)**2
    def ev(X):
        X,c=lm(H,Iobs,X,iters=80); F,_=calc(H,X); Fx,_=calc(Hx,X)
        return X,Rf(F,Ft),Rf(Fx,Ftx)
    cands=[]; truth=0
    def move(X,k):
        Xp=X.copy()
        for j in rng.choice(N,k,replace=False): Xp[j]=rng.random(3)
        return Xp
    for i in range(400):                      # phase A: seeded at the truth
        k=1 if i<200 else 2
        X,R,Rx=ev(move(Xt,k))
        if Rx<0.05: truth+=1
        else: cands.append((R,'seed%d'%k,X))
    for i in range(200):                      # random starts
        X,R,Rx=ev(rng.random((N,3)))
        if Rx<0.05: truth+=1
        else: cands.append((R,'rand',X))
    cands.sort(key=lambda t:t[0]); best=cands[0][:2]
    for R0,src,X0 in cands[:3]:               # phase B: hop from the best three
        Xc,cur=X0,R0
        for hp in range(200):
            X,R,Rx=ev(move(Xc,int(rng.integers(1,3))))
            if Rx<0.05: truth+=1; continue
            if R<cur or rng.random()<np.exp(-(R-cur)/0.01): Xc,cur=X,R
            if R<best[0]: best=(R,'hop')
    return M,best,truth
N=int(sys.argv[1]); seed=int(sys.argv[2])
for rho in RHOS:
    M,b,t=run(N,rho,seed); print(N,seed,rho,M,"%.4f"%b[0],b[1],t,flush=True)

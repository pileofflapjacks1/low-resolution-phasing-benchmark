"""Ambiguity profile: lowest R of competitors binned by fraction of atoms misplaced (>0.5 A,
cell 18 A^3/atom) after best origin/hand alignment. usage: profile.py N seed"""
import numpy as np, sys
from margin import refl, calc, lm, Rf
RHOS=[1.2,1.5,2.0,2.5,3.0,4.0]; EDGES=[0.10,0.25,0.50,0.75,1.01]
def fwrong(X,Xt,tol):
    N=len(X); best=0
    for sgn in (1,-1):
        Y=sgn*X
        sh=(Xt[None,:,:]-Y[:,None,:]).reshape(-1,3)            # N*N candidate shifts
        for s0 in range(0,len(sh),64):
            S=sh[s0:s0+64]                                      # c x 3
            D=Y[None,:,None,:]+S[:,None,None,:]-Xt[None,None,:,:]; D-=np.round(D)
            ok=(D**2).sum(-1)<tol*tol                           # c x N x N
            m=np.minimum(ok.any(2).sum(1),ok.any(1).sum(1)).max()
            best=max(best,m)
    return 1-best/N
def run(N,rho,seed):
    rng=np.random.default_rng(100000*N+seed)
    M=int(round(rho*3*(N-1))); Hall=refl(4*M+60); H=Hall[:M]; Hx=Hall[M:]
    Xt=rng.random((N,3)); Ft,_=calc(H,Xt); Ftx,_=calc(Hx,Xt); Iobs=abs(Ft)**2
    tol=0.5/(18.0*N)**(1/3)
    prof=[9.0]*len(EDGES); truth=0
    def ev(X):
        nonlocal truth
        X,c=lm(H,Iobs,X,iters=80); F,_=calc(H,X); Fx,_=calc(Hx,X); R=Rf(F,Ft); Rx=Rf(Fx,Ftx)
        if Rx<0.05: truth+=1; return X,None,None
        fw=fwrong(X,Xt,tol) if R<0.30 else 1.0
        b=next(i for i,e in enumerate(EDGES) if fw<e); prof[b]=min(prof[b],R)
        return X,R,fw
    def move(X,k):
        Xp=X.copy()
        for j in rng.choice(N,k,replace=False): Xp[j]=rng.random(3)
        return Xp
    near=[];far=[]
    for i in range(400):
        k=[1,2,3,max(3,N//4)][i//100]
        X,R,fw=ev(move(Xt,k))
        if R is not None: (far if fw>=0.5 else near).append((R,X))
    for i in range(300):
        X,R,fw=ev(rng.random((N,3)))
        if R is not None: (far if fw>=0.5 else near).append((R,X))
    near.sort(key=lambda t:t[0]); far.sort(key=lambda t:t[0])
    for R0,X0 in near[:1]+far[:3]:
        Xc,cur=X0,R0
        for hp in range(200):
            X,R,fw=ev(move(Xc,int(rng.integers(1,3))))
            if R is None: continue
            if R<cur or rng.random()<np.exp(-(R-cur)/0.01): Xc,cur=X,R
    return M,prof,truth
if __name__=="__main__":
    N=int(sys.argv[1]); seed=int(sys.argv[2])
    for rho in RHOS:
        M,p,t=run(N,rho,seed); print(N,seed,rho,M," ".join("%.4f"%x for x in p),t,flush=True)

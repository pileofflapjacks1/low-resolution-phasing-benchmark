"""Distribution of R over local minima reached from random starts. usage: minima_stats.py N"""
import numpy as np, sys
from margin import refl, calc, lm, Rf
N=int(sys.argv[1])
for rho in [1.2,1.5,2.0,2.5,3.0,4.0]:
    Rs=[]
    for seed in range(2):
        rng=np.random.default_rng(100000*N+seed)
        M=int(round(rho*3*(N-1))); Hall=refl(4*M+60); H=Hall[:M]; Hx=Hall[M:]
        Xt=rng.random((N,3)); Ft,_=calc(H,Xt); Ftx,_=calc(Hx,Xt); Iobs=abs(Ft)**2
        R0=[Rf(calc(H,rng.random((N,3)))[0],Ft) for _ in range(300)]
        for i in range(250):
            X,c=lm(H,Iobs,rng.random((N,3)),iters=80); F,_=calc(H,X); Fx,_=calc(Hx,X)
            if Rf(Fx,Ftx)>0.05: Rs.append(Rf(F,Ft))
    Rs=np.array(Rs)
    print(N,rho,M,"random R mean %.3f sd %.3f | minima mean %.4f sd %.4f sd*sqrt(M) %.3f min %.4f skew %.2f"%(np.mean(R0),np.std(R0),Rs.mean(),Rs.std(),Rs.std()*M**.5,Rs.min(),((Rs-Rs.mean())**3).mean()/Rs.std()**3),flush=True)

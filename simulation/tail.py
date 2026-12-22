"""Running minimum of R over local minima vs number of random starts (one target). usage: tail.py N rho nstarts seed"""
import numpy as np, sys
from margin import refl, calc, lm, Rf
from ambiguity_profile import fwrong
N=int(sys.argv[1]); rho=float(sys.argv[2]); n=int(sys.argv[3]); seed=int(sys.argv[4])
rng=np.random.default_rng(100000*N+seed)
M=int(round(rho*3*(N-1))); Hall=refl(4*M+60); H=Hall[:M]; Hx=Hall[M:]
Xt=rng.random((N,3)); Ft,_=calc(H,Xt); Ftx,_=calc(Hx,Xt); Iobs=abs(Ft)**2; tol=0.5/(18.0*N)**(1/3)
Rs=[]; fw=[]; truth=0
for i in range(n):
    X,c=lm(H,Iobs,rng.random((N,3)),iters=80); F,_=calc(H,X); Fx,_=calc(Hx,X)
    if Rf(Fx,Ftx)<0.05: truth+=1; continue
    R=Rf(F,Ft); Rs.append(R); fw.append(fwrong(X,Xt,tol) if R<0.2 else 1.0)
Rs=np.array(Rs); fw=np.array(fw); far=Rs[fw>=0.5]
mu,sd=Rs.mean(),Rs.std()
out=[]
for k in [100,300,1000,3000,10000,30000]:
    if k<=len(far): out.append("%d:%.4f(z=%.2f,gauss %.2f)"%(k,far[:k].min(),(far[:k].min()-mu)/sd,-np.sqrt(2*np.log(k))))
print(N,rho,"seed",seed,"M",M,"minima %d truth %d mean %.4f sd %.4f sd*sqrtM %.3f | running min of far:"%(len(Rs),truth,mu,sd,sd*M**.5)," ".join(out),"| near(<50%% wrong) min %.4f count %d"%(Rs[fw<0.5].min() if (fw<0.5).any() else 9,(fw<0.5).sum()),flush=True)

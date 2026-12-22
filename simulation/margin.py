"""Ambiguity margin: how well does the best WRONG structure fit error-free
intensities, as a function of reflections per coordinate rho = M/(3N-3)?
Equal point atoms, P1, cubic metric, lowest-resolution reflections first."""
import numpy as np, sys, itertools
def refl(M):
    L=8; hs=[]
    for h,k,l in itertools.product(range(-L,L+1),repeat=3):
        if (h,k,l)>(0,0,0): hs.append((h*h+k*k+l*l,h,k,l))
    hs.sort(); return np.array([x[1:] for x in hs[:M]],float)
def calc(H,X):
    ph=np.exp(2j*np.pi*H@X.T)            # M x N
    F=ph.sum(1); return F,ph
def lm(H,Iobs,X,iters=150):
    N=X.shape[0]; lam=1e-2
    F,ph=calc(H,X); r=(abs(F)**2-Iobs)/N; c=r@r
    for it in range(iters):
        G=-4*np.pi*np.imag(np.conj(F)[:,None]*ph)/N      # M x N
        J=(G[:,:,None]*H[:,None,:]).reshape(len(H),3*N)
        A=J.T@J; g=J.T@r
        for _ in range(8):
            try: d=np.linalg.solve(A+lam*np.diag(np.diag(A)+1e-9),-g)
            except np.linalg.LinAlgError: lam*=10; continue
            Xn=X+d.reshape(N,3); Fn,phn=calc(H,Xn); rn=(abs(Fn)**2-Iobs)/N; cn=rn@rn
            if cn<c: X,F,ph,r=Xn,Fn,phn,rn; dc=c-cn; c=cn; lam=max(lam/3,1e-9); break
            lam*=4
        else: break
        if c<1e-22 or dc<1e-14*max(c,1e-30): break
    return X,c
def Rf(Fa,Fo): return np.abs(np.abs(Fa)-np.abs(Fo)).sum()/np.abs(Fo).sum()
def run(N,rho,seed,starts):
    rng=np.random.default_rng(seed)
    M=int(round(rho*3*(N-1))); Hall=refl(4*M+60); H=Hall[:M]; Hx=Hall[M:]
    Xt=rng.random((N,3)); Ft,_=calc(H,Xt); Ftx,_=calc(Hx,Xt); Iobs=abs(Ft)**2
    best=9; found=0; nwrong_exact=0
    for s in range(starts):
        X,c=lm(H,Iobs,rng.random((N,3)))
        F,_=calc(H,X); Fx,_=calc(Hx,X)
        R=Rf(F,Ft); Rx=Rf(Fx,Ftx)
        if Rx<1e-3: found+=1          # same structure (fits unseen data)
        else:
            best=min(best,R)
            if R<1e-5: nwrong_exact+=1
    return M,found,best,nwrong_exact
if __name__=="__main__":
    N=int(sys.argv[1]); starts=int(sys.argv[2])
    for rho in [1.0,1.2,1.5,2.0,2.5,3.0,4.0]:
        out=[run(N,rho,sd,starts) for sd in range(4)]
        print(N,rho,"M",out[0][0],"found",[o[1] for o in out],"bestwrongR",["%.4f"%o[2] for o in out],"exactwrong",[o[3] for o in out],flush=True)

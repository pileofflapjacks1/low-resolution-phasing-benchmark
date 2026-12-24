from core import *
N='4lzt,7p6m,1ps5,2pc2,2d4j,193l,8dz7,1aki,2fbb'.split(','); S=Set(N,'193l','rot_lyso9.npz','S3'); rng=np.random.default_rng(0); tt=[S.truet(i) for i in range(S.n)]
def lin(r,use):  # best common density for amplitudes + model phases
    T=np.concatenate([r.T(i,tt[i]) for i in use]); A=np.concatenate([T.real,T.imag]); 
    v=[]
    for i in use:
        f=S.F[i]; o=r.tr[i]; q=S.truet(i); v.append(r.b[i]*np.exp(1j*np.angle(o)))
    v=np.concatenate(v); y=np.concatenate([v.real,v.imag]); c=np.linalg.lstsq(A,y,rcond=1e-2)[0]; z=T@c; return abs(abs(z)-abs(v)).sum()/abs(v).sum(),np.degrees((abs(v)*abs(np.angle(z/v))).sum()/abs(v).sum())
for d in(8,6,5):
    r=Res(S,d,outline(S.xyz,22100,20,d/2),S.trueO); r2=Res(S,d,ball(20,d/2))
    for use in ([0,1],[0,1,2,3,4],[5,6,7,8],[5,8],[6,7,8],[5,6,7],[5,7,8],[2,5,8],[0,5,8],[0,4,5,6,7,8],list(range(9))):
        out=[]
        for q in (r,r2):
            R,rho,u=q.solve(tt,use,rng); j=np.argmin(R); w=[q.solve([t+rng.uniform(-20,20,3) for t in tt],use,rng)[0].min() for _ in range(3)]; out.append('%.3f vs %.3f(%.3f) err %.0f d/p %.1f'%(R[j],np.mean(w),np.std(w),q.err(u[:,j],use)[0],len(u)/q.rank))
        print(d,use,'outline',out[0],'| ball',out[1],flush=True)

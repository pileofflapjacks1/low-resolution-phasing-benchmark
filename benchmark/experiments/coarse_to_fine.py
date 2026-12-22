import sys, os, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from symmetry_margin import Model, ZNUM
from score import read_atoms
bench=os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "pilot")
cid, cut, mult, seed, nst = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
m=Model(bench,cid,cut); el,tp=read_atoms(f"{bench}/truth/{cid}.xyz"); n=len(tp)
w=np.array([ZNUM[e] for e in el],float); w/=np.sqrt((w**2).sum()); rng=np.random.default_rng(seed)
d=np.array([m.cell.calculate_d([int(x) for x in h]) for h in m.H]); order=np.argsort(-d)
Hf,Af=m.H[order],m.A[order]; M=len(Hf)
def setsub(k):
    m.H=Hf[:k]; m.A=Af[:k]; m.HR=[m.H@r for r in m.rot]; m.ph=[np.exp(2j*np.pi*(m.H@t)) for t in m.tran]
stages=8
for s in range(nst):
    t0=time.time(); ws=w[rng.permutation(n)]
    setsub(M); pos=m.random_start(n,rng)
    for st in range(stages):
        k=int(max(3*n*0.6, M*((st+1)/stages)**1.5)); k=min(M,k)
        setsub(k)
        T0=0.03 if st==0 else 0.012
        pos,R=m.anneal(pos,ws,rng,mult*n//stages,T0,0.002,0.5 if st==0 else 0.25,0.04)
    setsub(M); pos,R=m.anneal(pos,ws,rng,800*n,1e-9,1e-9,0.03,0.01)
    print(cid,cut,"R %.3f right %.2f %.0fs"%(R,m.right(pos),time.time()-t0),flush=True)

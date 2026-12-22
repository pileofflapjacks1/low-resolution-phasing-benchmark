import sys, os, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from symmetry_margin import Model, ZNUM
from score import read_atoms
bench=os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "pilot")
cid, cut, mult, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
m=Model(bench,cid,cut); el,tp=read_atoms(f"{bench}/truth/{cid}.xyz"); n=len(tp)
w=np.array([ZNUM[e] for e in el],float); w/=np.sqrt((w**2).sum()); rng=np.random.default_rng(seed)
for s in range(int(sys.argv[5])):
    t0=time.time(); ws=w[rng.permutation(n)]
    pos=m.random_start(n,rng)
    pos,R=m.anneal(pos,ws,rng,mult*n,0.03,0.001,0.6,0.03)
    pos,R=m.anneal(pos,ws,rng,800*n,1e-9,1e-9,0.03,0.01)
    print(cid,cut,mult,"R %.3f right %.2f %.0fs"%(R,m.right(pos),time.time()-t0),flush=True)

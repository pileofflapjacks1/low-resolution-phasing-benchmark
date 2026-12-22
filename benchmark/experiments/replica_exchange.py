import sys, os, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from symmetry_margin import Model, ZNUM
from score import read_atoms
bench=os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "pilot")
cid, cut, sweeps, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
m=Model(bench,cid,cut); el,tp=read_atoms(f"{bench}/truth/{cid}.xyz"); n=len(tp)
w=np.array([ZNUM[e] for e in el],float); w/=np.sqrt((w**2).sum()); rng=np.random.default_rng(seed)
Ts=np.geomspace(0.003,0.02,8); steps=np.geomspace(0.05,0.4,8)
ws=np.sort(w)  # fixed weight order; atoms are exchangeable by moves? keep random assignment
ws=w[rng.permutation(n)]
reps=[m.random_start(n,rng) for _ in Ts]; Rs=[None]*8
t0=time.time(); best=(9,None)
for sw in range(sweeps):
    for k in range(8):
        reps[k],Rs[k]=m.anneal(reps[k],ws,rng,20*n,Ts[k],Ts[k],steps[k],steps[k])
    for k in range(sw%2,7,2):
        if rng.random()<np.exp((Rs[k]-Rs[k+1])*(1/Ts[k]-1/Ts[k+1])):
            reps[k],reps[k+1]=reps[k+1],reps[k]; Rs[k],Rs[k+1]=Rs[k+1],Rs[k]
    if Rs[0]<best[0]: best=(Rs[0],reps[0].copy())
    if sw%100==99: print(sw,"R0 %.3f best %.3f right(best) %.2f  Rs"%(Rs[0],best[0],m.right(best[1]))," ".join("%.2f"%r for r in Rs),"%.0fs"%(time.time()-t0),flush=True)
pos,R=m.anneal(best[1],ws,rng,800*n,1e-9,1e-9,0.03,0.01)
print("FINAL",cid,cut,"R %.3f right %.2f"%(R,m.right(pos)))

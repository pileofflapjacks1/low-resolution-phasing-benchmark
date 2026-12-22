"""Blind test. usage: blind.py ID  -> lines: ID d K nrefl rho pred | solver lowest-R err | all errs | secs"""
import os, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "solver"))
import time, numpy as np
from real_data_test import read_cif, read_hkl, recip_metric, Problem, rank_phasing, align, Z, TAU
cid=sys.argv[1]; folder=os.path.join(ROOT,"data","cod_blind")
cell, sg, el, xyz, occ = read_cif(f"{folder}/{cid}.cif"); I = read_hkl(f"{folder}/{cid}.hkl")
heavy=[e!="H" for e in el]; K=int(round(sum(o for o,h in zip(occ,heavy) if h)))
zz=np.array([Z[e] for e in el])*occ; zh=zz[heavy]; E0=zh.sum()/np.sqrt((zh**2).sum())
rng=np.random.default_rng(0)
for d in [2.0,1.9,1.8,1.7,1.6,1.5]:
    p=Problem(cell,I,d); n=int(p.obs.sum())//2; rho=n/(3*K-3)
    comp=p.obs.sum()/(len(p.D)-1)
    if len(sys.argv)>2:
        print(cid,d,K,n,"%.2f"%rho,"comp %.2f"%comp,"PRED_SOLVABLE" if rho>=2.1 else "PRED_NOT",sorted(set(el)),flush=True); continue
    Ftrue=np.exp(TAU*p.D@xyz.T)@zz; sel=p.obs&p.cov; t0=time.time(); runs=[]
    for s in range(4):
        R,F,V=rank_phasing(p,K,E0,rng,iters=1500); runs.append((R,align(p,F,Ftrue,sel)))
    runs.sort()
    print(cid,d,K,n,"%.2f"%rho,"| lowestR_err %.0f | all"%runs[0][1],",".join("%.0f"%e for _,e in runs),"| %.0fs"%(time.time()-t0),flush=True)

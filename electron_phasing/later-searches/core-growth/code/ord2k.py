import sys,importlib.util; sys.path.insert(0,'/mnt/project-files/electron-phasing/rounds'); import bench; from vec import Eng; from multiprocessing import get_context; import numpy as np
sp=importlib.util.spec_from_file_location('b','/mnt/project-files/electron-phasing/rounds/solvers/baseline.py'); B=importlib.util.module_from_spec(sp); sp.loader.exec_module(B)
for t in sys.argv[1:]:
    en=('crambin',t,1024,''); P,o=bench.load(en,False); E=Eng(P,o)
    def job(s): return B.solve(E,s)
    with get_context('fork').Pool(4) as p: R=p.map(job,[7700000+10*i for i in range(64)],chunksize=1)
    e=np.concatenate([r[0] for r in R]); z=np.concatenate([r[1] for r in R],1); c=bench.judge(en,P,o,z); print(t,'ordinary 2048 starts: top %.0f median %.0f, cc of top %.2f, right starts %d'%(e.max(),np.median(e),c[e.argmax()],(c>=.5).sum()),flush=True)

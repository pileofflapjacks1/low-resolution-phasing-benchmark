import sys,numpy as np; sys.path.insert(0,'/home/user/ly/code'); from axis import best,U,rotq
from dials.array_family import flex
t=flex.reflection_table.from_file(sys.argv[1]); X=np.array(t['xyzobs.px.value']); K=1/.02508
v=np.c_[(X[:,0]-1031)*.016,-(X[:,1]-1042)*.016,np.full(len(X),-1245.)]; v/=np.linalg.norm(v,axis=1)[:,None]; q=K*v+np.array([0,0,K]); n=np.linalg.norm(q,axis=1); m=(n>.04)&(n<.3); q=q[m];z=X[m,2]
TL=np.concatenate([U*l for l in np.arange(41.6,43.6,.5)]); rng=np.random.default_rng(0)
R=[]
for s in (1,-1):
    for w in np.arange(.3,2.05,.1):
        Q=rotq(q,z,np.radians(177.9),s*w); a=best(Q,TL); o=np.argsort(-a)[:6]; b=max(best(Q,TL[i]+rng.normal(size=(600,3))*.6).max() for i in o); R.append((round(float(b),3),round(s*w,2)))
R.sort(reverse=True); print(sys.argv[1],len(q),R[:10],'median',np.median([r[0] for r in R]))

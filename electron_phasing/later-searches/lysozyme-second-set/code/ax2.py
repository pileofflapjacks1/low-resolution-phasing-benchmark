"""ax2.py strong.refl cx cy [D] : axis azimuth from lattice-plane fit; repeats 30-45 A; no structure"""
import sys,numpy as np; sys.path.insert(0,'/home/user/ly/code'); from axis import best,U,rotq
from dials.array_family import flex
t=flex.reflection_table.from_file(sys.argv[1]); x=np.array(t['xyzobs.px.value']); cx,cy=map(float,sys.argv[2:4]); D=float(sys.argv[4]) if len(sys.argv)>4 else 960.; K=1/.02508
v=np.c_[(x[:,0]-cx)*.016,-(x[:,1]-cy)*.016,np.full(len(x),-D)]; v/=np.linalg.norm(v,axis=1)[:,None]; q=K*v+np.array([0,0,K]); n=np.linalg.norm(q,axis=1); m=(n>.05)&(n<.4); q=q[m]; z=x[m,2]; print(len(q),'spots, d range',1/n.max())
TL=np.concatenate([U*l for l in np.arange(33,45,.9)]); R=[]
for az in range(0,360,5): s=best(rotq(q,z,np.radians(az),.9),TL); i=s.argmax(); R.append((round(float(s[i]),3),az,round(float(np.linalg.norm(TL[i])),1)))
R.sort(reverse=True); print(R[:8],'median',np.median([r[0] for r in R]))

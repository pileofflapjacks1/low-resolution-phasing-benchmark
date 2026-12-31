import sys,numpy as np; sys.path.insert(0,'/home/user/ly/code'); from axis import best,U,rotq
from dials.array_family import flex
from scipy.optimize import minimize
t=flex.reflection_table.from_file(sys.argv[1]); X=np.array(t['xyzobs.px.value']); K=1/.02508
def qs(cx,cy,D,az,w=.9):
    v=np.c_[(X[:,0]-cx)*.016,-(X[:,1]-cy)*.016,np.full(len(X),-D)]; v/=np.linalg.norm(v,axis=1)[:,None]; q=K*v+np.array([0,0,K]); n=np.linalg.norm(q,axis=1); m=(n>.03)&(n<.35); return rotq(q[m],X[m,2],np.radians(az),w)
def f(p,V): # p: cx cy az, vectors
    q=qs(p[0],p[1],960,p[2]); return -sum(np.cos(2*np.pi*(q@v)).mean() for v in V)
C=(1030.,1045.); R=[]
for az in (173,175,177,179):
    q=qs(*C,960,az); T=np.concatenate([U*l for l in np.arange(30,37,.7)]); s=best(q,T); v=T[s.argmax()]; r=minimize(lambda p:f((p[0],p[1],p[2]),[p[3:]]),[*C,az,*v],method='Nelder-Mead',options=dict(maxiter=1500,initial_simplex=np.array([[*C,az,*v]]+[[*C,az,*v]+np.eye(6)[i]*[5,5,2,1,1,1][i] for i in range(6)]))); R.append((-r.fun,r.x)); print(az,s.max().round(3),'->',round(-r.fun,3),r.x.round(2),'len',np.linalg.norm(r.x[3:]).round(2),flush=True)
R.sort(key=lambda a:-a[0]); p=R[0][1]; q=qs(p[0],p[1],960,p[2]); c=p[3:]; rng=np.random.default_rng(0); L=[]
G=np.concatenate([U*l for l in np.arange(60,78,.6)]); s=best(q,G); o=np.argsort(-s)[:300]
for i in o:
    r=G[i]+rng.normal(size=(150,3))*.5; z=best(q,r); L.append((z.max(),*r[z.argmax()]))
L=np.array(sorted(L,reverse=True)); keep=[]
for l in L:
    if all(np.linalg.norm(l[1:]-k[1:])>4 and np.linalg.norm(l[1:]+k[1:])>4 for k in keep): keep.append(l)
print('c',c.round(2),np.linalg.norm(c).round(2))
for k in keep[:8]: print(k.round(2),'len %.2f angle to c %.1f'%(np.linalg.norm(k[1:]),np.degrees(np.arccos(k[1:]@c/np.linalg.norm(c)/np.linalg.norm(k[1:])))),'to first %.1f'%np.degrees(np.arccos(np.clip(k[1:]@keep[0][1:]/np.linalg.norm(keep[0][1:])/np.linalg.norm(k[1:]),-1,1))))

"""lam.py : smallest rotation (over the symmetry of the crystal) between the orientations of every cross-half pair, same stage angle. Close pairs are the same crystal"""
import pickle,numpy as np
X={x['run']:x for x in pickle.load(open('/home/user/pk/gC.pkl','rb'))}; h1='w1 w12 w13 d4 c5 a3 a6 a8 b6'.split(); h2='w3 w32 w33 d5 b7 a4 a7 a9 b2'.split()
def U(x,deg):
    p=np.degrees(x['phi']); 
    if deg<p.min() or deg>p.max(): return
    i=abs(p-deg).argmin(); A=x['A'][i]; ax=x['axis']/np.linalg.norm(x['axis']); t=x['phi'][i]; K=np.array([[0,-ax[2],ax[1]],[ax[2],0,-ax[0]],[-ax[1],ax[0],0]]); R=np.eye(3)+np.sin(t)*K+(1-np.cos(t))*K@K; u,_,v=np.linalg.svd(R@A/np.linalg.norm(A,axis=0)); return u@v
G=[np.array(g) for g in ([[1,0,0],[0,1,0],[0,0,1]],[[0,-1,0],[1,0,0],[0,0,1]],[[-1,0,0],[0,-1,0],[0,0,1]],[[0,1,0],[-1,0,0],[0,0,1]])]; G+=[g@np.diag([1,-1,-1]) for g in G]; r=[]
for a in h1:
    for b in h2:
        v=[min(np.degrees(np.arccos(np.clip((np.trace(U(X[a],d)@g@U(X[b],d).T)-1)/2,-1,1))) for g in G) for d in (5,20,40,60) if U(X[a],d) is not None and U(X[b],d) is not None]
        if v: r.append((np.mean(v),a,b,np.round(v,1)))
for q in sorted(r,key=lambda q:q[0])[:5]: print(q)
print('pairs compared',len(r),'of 81')

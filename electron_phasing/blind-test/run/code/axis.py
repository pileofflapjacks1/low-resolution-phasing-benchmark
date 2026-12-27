"""find rotation axis azimuth and frame width from how well spots fall on planes of one repeat (no structure)"""
import sys,numpy as np,numba as nb
@nb.njit(parallel=True,fastmath=True)
def best(Q,T):
    out=np.zeros(len(T))
    for i in nb.prange(len(T)):
        c=0.;s=0.
        for j in range(len(Q)):
            p=6.283185307*(Q[j,0]*T[i,0]+Q[j,1]*T[i,1]+Q[j,2]*T[i,2]); c+=np.cos(p); s+=np.sin(p)
        out[i]=c/len(Q)
    return out
n=4000; k=np.arange(n)+.5; ph=np.arccos(1-k/n); th=np.pi*(1+5**.5)*k; U=np.c_[np.cos(th)*np.sin(ph),np.sin(th)*np.sin(ph),np.cos(ph)]
TL=np.concatenate([U*l for l in np.arange(36,41,.8)])
def load(r):
    N=np.load('/home/user/ly/pr/%s/s.npz'%r); x=N['x'];c=N['c'];K=float(N['K']);D=float(N['D']);px=float(N['px'])
    v=np.c_[(x[:,0]-c[0])*px,-(x[:,1]-c[1])*px,np.full(len(x),-D)]; v/=np.linalg.norm(v,axis=1)[:,None]; q=K*v+np.array([0,0,K]); m=(np.linalg.norm(q,axis=1)>.04)&(np.linalg.norm(q,axis=1)<.4); return q[m],x[m,2]
def rotq(q,z,az,w):
    a=np.array([np.cos(az),np.sin(az),0]); f=-np.radians(w)*(z-z.mean()); return q*np.cos(f)[:,None]+np.cross(a,q)*np.sin(f)[:,None]+(q@a)[:,None]*a*(1-np.cos(f))[:,None]
if __name__=='__main__':
    for r in sys.argv[1:]:
        q,z=load(r); R=[]
        for az in range(0,360,6): s=best(rotq(q,z,np.radians(az),.9),TL); R.append((s.max(),az))
        R.sort(reverse=True); print(r,len(q),'axis scan',[(round(a,3),b) for a,b in R[:6]],'median %.3f'%np.median([a for a,_ in R])); az0=R[0][1]
        R=[]
        for az in np.arange(az0-6,az0+7,2):
            for w in (.45,.6,.75,.8,.85,.9,.95,1.,1.1,1.3,1.8): R.append((round(float(best(rotq(q,z,np.radians(az),w),TL).max()),3),int(az),w))
        R.sort(reverse=True); print('   fine',R[:6],flush=True)

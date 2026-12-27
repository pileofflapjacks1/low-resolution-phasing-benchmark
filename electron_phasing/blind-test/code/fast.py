"""Faster heat-bath search; same algorithm as phase.anneal with one stage, phases stored as unit complex numbers."""
import os,sys; sys.path.insert(0,'/home/user/ed/code')
from pipe import *
@nb.njit(cache=True,fastmath=True)
def heat(m,cen,ptr,o1,o2,s0,s1,s2,W,Tl,z0,seed):
    np.random.seed(seed); z=np.empty(m,np.complex128)
    for i in range(m):
        f=np.random.random()*2*np.pi
        if cen[i]: f=np.pi*(np.random.random()<.5)
        z[i]=np.exp(1j*f)
    if len(z0)==m: z[:]=z0
    for sw in range(len(Tl)):
        T=Tl[sw]
        for i in np.random.permutation(m):
            x=0.;y=0.
            for q in range(ptr[i],ptr[i+1]):
                a=z[o1[q]];b=z[o2[q]]; ai=a.imag*s1[q]; bi=b.imag*s2[q]
                re=a.real*b.real-ai*bi; im=a.real*bi+ai*b.real; w=W[q]
                x+=w.real*re-w.imag*im; y+=(w.real*im+w.imag*re)*s0[q]
            if cen[i]:
                e=max(-50.,min(50.,2*x/T)); z[i]=1. if np.random.random()<1/(1+np.exp(-e)) else -1.
                continue
            r=np.sqrt(x*x+y*y)/T; mu=-np.arctan2(y,x)
            if r>200: f=mu+np.random.normal()/np.sqrt(r)
            elif r>1e-6: f=np.random.vonmises(mu,r)
            else: f=np.random.random()*2*np.pi
            z[i]=np.exp(1j*f)
    return z
def compact(P,nref,W=None):
    """triplets among the nref best-connected reflections, as flat arrays"""
    order=ordering(P,nref); W=P['W'] if W is None else W; pos=-np.ones(P['nu'],int); pos[order]=np.arange(len(order)); t=pos[P['tri']]; m=(t>=0).all(1); t=t[m]; s=P['sgn'][m].astype(float); w=W[m]; r=[]
    for i in range(3): j,k=(i+1)%3,(i+2)%3; r.append(np.c_[t[:,i],t[:,j],t[:,k],s[:,i],s[:,j],s[:,k],np.arange(len(t))])
    r=np.concatenate(r); r=r[np.argsort(r[:,0],kind='stable')]; ptr=np.searchsorted(r[:,0],np.arange(len(order)+1)); w=w[r[:,6].astype(int)]
    return order,(ptr.astype(np.int64),r[:,1].astype(np.int64),r[:,2].astype(np.int64),r[:,3].copy(),r[:,4].copy(),r[:,5].copy(),w)
def _run(a): 
    m,cen,arr,Tl,seed,order,P=a; z=heat(m,cen,*arr,Tl,np.zeros(0,complex),seed); phi=np.zeros(P['nu']); phi[order]=np.angle(z); return score(P,phi,order),phi
def go(P,nref,starts,sweeps,seed=0,procs=4,Tm=1.,Tl=None):
    from multiprocessing import get_context
    order,arr=compact(P,nref); ptr=arr[0]; W=np.abs(arr[-1]); loc=np.array([W[ptr[i]:ptr[i+1]].max(initial=0) for i in range(max(8,nref//4))]); T0=float(np.median(loc))*Tm
    if Tl is None: Tl=T0*(1-np.arange(sweeps)/sweeps)**2+1e-9
    Q={k:P[k] for k in('nu','W','tri','sgn')}; args=[(len(order),P['cen'][order],arr,np.asarray(Tl,float),seed+i,order,Q) for i in range(starts)]
    with get_context('fork').Pool(procs) as p: R=p.map(_run,args,chunksize=1)
    R.sort(key=lambda r:-r[0]); return order,R

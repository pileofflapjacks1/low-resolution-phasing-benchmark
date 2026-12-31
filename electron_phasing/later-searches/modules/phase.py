"""Own implementation of three-beam interference phasing. Input per crystal: U0 (orientation), rotation axis,
k0 direction, observations (h,k,l,phi,I,sig). No atomic model used."""
import os; os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import numpy as np, numba as nb
from dyn import *
def sym_p21(H):
    """map to unique hkl; returns uniq idx key, sign s, shift d (cycles): phi(H)=s*phi(u)+2pi*d for U=sum V exp(-2pi i hx)"""
    H=np.asarray(H,int); best=None
    # ops: identity, 2_1 (h,k,l)->(-h,k,-l) with phase k/2, and Friedel
    cand=[(H,1,np.zeros(len(H))),(H*[-1,1,-1],1,(H[:,1]%2)*.5),(-H,-1,np.zeros(len(H))),(-H*[-1,1,-1],-1,(H[:,1]%2)*.5)]
    key=np.stack([((c[0][:,0]+200)*400+(c[0][:,1]+200))*400+c[0][:,2]+200 for c in cand]); w=key.argmax(0); n=np.arange(len(H))
    hu=np.stack([c[0] for c in cand])[w,n]; s=np.array([c[1] for c in cand])[w]; d=np.stack([c[2] for c in cand])[w,n]
    return hu,key[w,n],s,d
@nb.njit(cache=True,fastmath=True)
def three(ts,wt,Sg,Sh,ug,uh,ud,phs):
    """thickness-averaged |psi_g|^2 for 3 beams (0,h,g); u=|U|/2K, triplet phase in phs"""
    A=np.zeros((3,3),np.complex128); I=0.0
    A[1,1]=Sh;A[2,2]=Sg; A[1,0]=uh;A[0,1]=uh; A[2,1]=ud;A[1,2]=ud
    A[2,0]=ug*np.exp(-1j*phs); A[0,2]=np.conj(A[2,0])   # triplet = phi_h+phi_(g-h)-phi_g
    # eigenvalues analytically; [2,0] element of exp via Lagrange projectors
    q=(Sh+Sg)/3; p2=(q*q+(Sh-q)**2+(Sg-q)**2+2*(uh*uh+ud*ud+ug*ug)); pp=np.sqrt(p2/6)+1e-18
    a0=-q;a1=Sh-q;a2=Sg-q
    det=a0*a1*a2+2*(uh*ud*ug*np.cos(phs))-a0*ud*ud-a1*ug*ug-a2*uh*uh
    r=det/(2*pp**3); r=max(-1.,min(1.,r)); f=np.arccos(r)/3
    e0=q+2*pp*np.cos(f); e2=q+2*pp*np.cos(f+2*np.pi/3); e1=3*q-e0-e2
    A20=A[2,0]; AA20=A[2,1]*A[1,0]+A[2,2]*A[2,0]   # (A^2)[2,0], A[0,0]=0
    c0=(AA20-(e1+e2)*A20)/((e0-e1)*(e0-e2)+1e-30); c1=(AA20-(e0+e2)*A20)/((e1-e0)*(e1-e2)+1e-30*(-1)); c2=(AA20-(e0+e1)*A20)/((e2-e0)*(e2-e1)+1e-30)
    for k in range(len(ts)):
        t=2j*np.pi*ts[k]; p=c0*np.exp(t*e0)+c1*np.exp(t*e1)+c2*np.exp(t*e2)
        I+=wt[k]*(p.real**2+p.imag**2)
    return I
@nb.njit(cache=True,fastmath=True)
def twob(ts,wt,Sg,ug):
    I=0.0; w=np.sqrt(Sg*Sg+4*ug*ug+1e-24)
    for k in range(len(ts)): I+=wt[k]*(4*ug*ug/(w*w))*np.sin(np.pi*ts[k]*w)**2
    return I
@nb.njit(cache=True,parallel=True,fastmath=True)
def coeffs(ts,wt,grid,dgrid,dSg,ug,ptr,Sh0,dSh,uh,ud,C):
    base=np.zeros(len(ug))
    for i in nb.prange(len(ug)):
        for q in range(len(grid)):
            base[i]+=dgrid*twob(ts,wt,grid[q],ug[i])/abs(dSg[i])
        for p in range(ptr[i],ptr[i+1]):
            c=0j
            for m in range(4):
                a=0.0
                for q in range(len(grid)):
                    a+=three(ts,wt,grid[q],Sh0[p]+dSh[p]*grid[q]/dSg[i],ug[i],uh[p],ud[p],m*np.pi/2)
                c+=a*np.exp(-1j*m*np.pi/2)
            C[p]=c*dgrid/abs(dSg[i])*.5     # I = mean + Re[C exp(i triplet)]
    return base
@nb.njit(cache=True)
def anneal(n,centric,offs,ptr,tri,sg,W,order,stages,sweeps,seed,Tscale):
    """maximise Q=Re sum_a W_a exp(i theta_a), theta=sum sg*phi. Heat-bath on each phase."""
    np.random.seed(seed); phi=np.random.random(n)*2*np.pi
    for i in range(n):
        if centric[i]: phi[i]=offs[i]+np.pi*(np.random.random()<.5)
    act=np.zeros(n,np.bool_)
    for st in range(len(stages)):
        act[:]=False
        for i in order[:stages[st]]: act[i]=True
        for sw in range(sweeps):
            T=Tscale*(1-sw/sweeps)**2*(1.0 if st==0 else .3)+1e-9
            for ii in np.random.permutation(stages[st]):
                i=order[ii]; z=0j
                for q in range(ptr[i],ptr[i+1]):
                    a=tri[q,0]; j=tri[q,1]; k=tri[q,2]
                    if not(act[j] and act[k]): continue
                    t=W[a]*np.exp(1j*(sg[q,1]*phi[j]+sg[q,2]*phi[k]))
                    z+= t if sg[q,0]>0 else np.conj(t)
                # contribution Re[z exp(i phi_i)]
                r=abs(z)/T; m=-np.angle(z)
                if centric[i]:
                    x=2*(z*np.exp(1j*offs[i])).real/T
                    p=1/(1+np.exp(-max(-50,min(50,x)))); phi[i]=offs[i]+(0 if np.random.random()<p else np.pi)
                elif r>200: phi[i]=m+np.random.normal()/np.sqrt(r)
                else:
                    phi[i]=np.random.vonmises(m,r) if r>1e-6 else np.random.random()*2*np.pi
    return phi

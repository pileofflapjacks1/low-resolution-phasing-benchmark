import os; os.environ['OPENBLAS_NUM_THREADS']='1'
import sys,numpy as np
from multiprocessing import Pool
from dyn import *
cell=(40.96,18.65,22.52,90,90.77,90); B,V=bmat(cell); O=np.linalg.inv(B).T
def model():
    x=[];e=[]
    for l in open('/home/user/ed/sim/pdb1crn.ent'):
        if l.startswith('ATOM'): x.append([float(l[30:38]),float(l[38:46]),float(l[46:54])]); e.append(l[76:78].strip() or l[12:14].strip()[0])
    x=np.array(x); e=np.array(e); c=x.mean(0)
    # molecule deliberately rotated, so this is NOT the real crystal structure
    R=rotv(np.array([.48,.6,.64]),1.9); x=(x-c)@R.T+O@np.array([.21,.1,.33])
    f=x@B; g=f*[-1,1,-1]+[0,.5,0]
    return np.vstack([f,g]),np.concatenate([e,e])
DS=1.8; H=hkls(B,DS); f,e=model(); F=structure_factors(H,B,f,e,6.0); U=GAMMA*F/(np.pi*V)
N=np.abs(H).max(0); T=np.zeros(2*(2*N)+1,complex)
H2=hkls(B,DS); T[tuple((H2+2*N).T)]=U
def crystal(seed):
    r=np.random.default_rng(seed); q=r.normal(size=4); q/=np.linalg.norm(q); w,x,y,z=q
    U0=np.array([[1-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w)],[2*(x*y+z*w),1-2*(x*x+z*z),2*(y*z-x*w)],[2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)]])
    ax=np.array([1.,0,0]); Tm=r.uniform(700,2200); ts=Tm*np.linspace(.4,1.6,7); k0=np.array([0,0,K])
    ph=np.radians(np.arange(-30,30,.06)); Q0=H@(U0@B).T
    acc=np.zeros(len(H)); 
    def exc(p): 
        Q=Q0@rotv(ax,p).T; return (K*K-((k0+Q)**2).sum(1))/(2*K)
    for p in ph:
        S=exc(p); ix=np.where(np.abs(S)<.009)[0]; ix=ix[np.argsort(np.abs(S[ix]))]
        h=H[ix]; A=T[tuple((h[:,None]-h[None]+2*N).transpose(2,0,1))].copy()   # out-of-range diffs never occur (|dh|<=2N)
        np.fill_diagonal(A,0); A/=2*K; A[np.diag_indices(len(ix))]=S[ix]
        ev,W=np.linalg.eigh(A); o=np.where((h==0).all(1))[0][0]
        c=np.exp(2j*np.pi*np.outer(ts,ev))*W[o].conj()
        psi=c@W.T; acc[ix]+=(np.abs(psi)**2).mean(0)
    S0=exc(ph[0]);S1=exc(ph[-1]); out=[]
    for i in np.where((S0*S1<0)&(H!=0).any(1))[0]:
        s=np.array([ (K*K-((k0+rotv(ax,p)@Q0[i])**2).sum())/(2*K) for p in ph[::25]]); z=np.where(s[1:]*s[:-1]<0)[0]
        if len(z)!=1: continue
        a=ph[::25][z[0]];b=ph[::25][z[0]+1]; p0=a+(b-a)*s[z[0]]/(s[z[0]]-s[z[0]+1])
        dS=abs(s[z[0]+1]-s[z[0]])/(b-a)
        if dS<.06 or abs(p0)>np.radians(29): continue
        out.append((*H[i],p0,acc[i]*np.radians(.06)))
    print(seed,Tm,len(out),flush=True)
    return dict(seed=seed,U0=U0,T=Tm,obs=np.array(out))
if __name__=='__main__':
    import pickle,time; n=int(sys.argv[1]); t=time.time()
    with Pool(4) as p: D=p.map(crystal,range(100,100+n),chunksize=1)
    pickle.dump(dict(cell=cell,H=H,F=F,crystals=D),open('/home/user/ed/sim/sim.pkl','wb')); print(time.time()-t)

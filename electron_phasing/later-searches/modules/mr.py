"""mr.py : place a model in the P21 crystal from measured amplitudes only (three angles, x and z). Known structure never used here."""
import sys; sys.path.insert(0,'/home/user/ed/code'); import numpy as np
from dyn import fe,bmat
from scipy.spatial.transform import Rotation as Ro
from scipy.optimize import minimize
from multiprocessing import Pool
CELL=(40.96,18.65,22.52,90,90.77,90); Bm,V=bmat(CELL)
def read(fn,lo=1,hi=999,bmax=1e9):
    x=[];e=[];b=[];r=[]
    for l in open(fn):
        if l[:4]=='ATOM' and l[76:78].strip()!='H' and l[16] in ' A' and lo<=int(l[22:26])<=hi: x.append([float(l[30+8*i:38+8*i]) for i in range(3)]);e.append(l[76:78].strip());b.append(float(l[60:66]));r.append(int(l[22:26]))
    x=np.array(x); return x-x.mean(0),np.array(e),np.array(b),np.array(r)
class MR:
    def __init__(s,P,mod,dmin,B=8.):
        x,e,_,_=mod; H=P['Hu']; q=np.linalg.norm(H@Bm.T,axis=1); m=P['good']&(q<1/dmin)&(q>1/15.)&(P['F']>0); s.idx=np.where(m)[0]; s.H=H[m]; s2=(q[m]/2)**2; s.x=x; s.els=sorted(set(e)); s.ix=[np.where(e==k)[0] for k in s.els]; s.f=[fe(k,s2)*np.exp(-B*s2) for k in s.els]
        s.S=s.H@Bm.T; s.S2=(s.H*[-1,1,-1])@Bm.T; s.par=np.exp(1j*np.pi*(s.H[:,1]%2)); s.bin=np.digitize(q[m],np.quantile(q[m],np.linspace(0,1,9)[1:-1])); s.E=s.norm(P['F'][m]**2)
        gx,gz=np.meshgrid(np.arange(0,.5,1/40.),np.arange(0,.5,1/22.),indexing='ij'); s.g=np.stack([gx.ravel(),gz.ravel()],1); s.ph=np.exp(-4j*np.pi*(s.H[:,[0,2]]@s.g.T))
    def norm(s,I):
        n=np.bincount(s.bin); return np.sqrt(np.maximum(I/(np.bincount(s.bin,I)/n)[s.bin],0))
    def G(s,R,S): 
        y=s.x@R.T; o=0
        for i,f in zip(s.ix,s.f): o=o+f*np.exp(-2j*np.pi*(S@y[i].T)).sum(1)
        return o
    def scan(s,R):
        a=s.G(R,s.S);b=s.G(R,s.S2)*s.par; I=(abs(a)**2+abs(b)**2)[:,None]+2*((a*b.conj())[:,None]*s.ph).real
        w=np.stack([np.bincount(s.bin,s_) for s_ in [np.ones(len(s.bin))]])[0]; mb=np.zeros((8,I.shape[1])); np.add.at(mb,s.bin,I); E=np.sqrt(np.maximum(I/(mb/w[:,None])[s.bin],0)); E=E-E.mean(0); o=s.E-s.E.mean(); c=(o@E)/np.sqrt((o@o)*(E*E).sum(0)); k=c.argmax(); return c[k],s.g[k]
    def F(s,R,t):   # x -> R x + t (fractional x,z); second copy (-x,y+1/2,-z)
        p=np.exp(-2j*np.pi*(s.H[:,[0,2]]@t)); return s.G(R,s.S)*p+s.G(R,s.S2)*s.par*p.conj()
    def cc(s,R,t): E=s.norm(abs(s.F(R,t))**2); return np.corrcoef(E,s.E)[0,1]
def _s(R): return M.scan(R)
def _r(a):
    R,t=a; f=lambda p:-M2.cc(Ro.from_rotvec(p[:3]).as_matrix()@R,t+p[3:]*.2); r=minimize(f,np.zeros(5),method='Nelder-Mead',options=dict(initial_simplex=np.vstack([np.zeros(5),np.eye(5)*.08]),maxiter=300,xatol=1e-3,fatol=1e-4)); return -r.fun,Ro.from_rotvec(r.x[:3]).as_matrix()@R,t+r.x[3:]*.2
def place(P,mod,d1=4.,d2=2.5,nrot=12000,ntop=40,seed=0):
    """returns list of (cc, R, t), best first"""
    global M,M2; M=MR(P,mod,d1);M2=MR(P,mod,d2); Rs=Ro.random(nrot,random_state=seed).as_matrix()
    with Pool(4) as p: A=p.map(_s,Rs,chunksize=50); o=np.argsort([-a[0] for a in A])[:ntop]; B=p.map(_r,[(Rs[i],A[i][1]) for i in o],chunksize=1)
    B.sort(key=lambda b:-b[0]); return B
def phases(P,mod,R,t,B=8.):
    m=MR(P,mod,1.9,B); f=np.zeros(P['nu'],complex); f[m.idx]=m.F(R,t); return f

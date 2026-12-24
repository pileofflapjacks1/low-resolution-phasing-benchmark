import os,sys; sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from paths import *
import sys; pass; import warnings; warnings.filterwarnings('ignore')
from tol import *; from multiprocessing import Pool
z_=np.load(ROTATION+'rot_M_2.5_15.npz'); idx={'4lzt':0,'193l':1,'8dz7':2,'1aki':3,'2fbb':4,'1ps5':5}
Qn=[z_['q%d'%idx[p]] for p in forms]   # common frame = 4lzt frame
h=2.0
def shape(vol,fw=20):
    half=36; st=1.; ax=np.arange(-half,half+st/2,st); g=np.zeros((len(ax),)*3); np.add.at(g,tuple(np.rint((xyz-c0+half)/st).astype(int).T),1); g=gaussian_filter(g,fw/2.3548/st)
    m=np.arange(-half//1.5,half//1.5+1)*1.5; X=np.stack(np.meshgrid(m,m,m,indexing='ij'),-1).reshape(-1,3); v=RGI((ax,)*3,g,bounds_error=False,fill_value=0)(X); return X[np.argsort(-v)[:int(vol/1.5**3)]]
class Form:
    def __init__(s,f):
        c=f['cell']; s.cell=c; s.dim=np.array([max(8,int(np.ceil(l/h/12))*12) for l in(c.a,c.b,c.c)]); s.fr=f['fr']; s.orth=np.array(c.orth.mat); s.ops=f['ops']; s.vox=c.volume/s.dim.prod()
        s.T=np.stack(np.meshgrid(*[np.arange(n) for n in s.dim],indexing='ij'),-1).reshape(-1,3); s.vox=c.volume/s.dim.prod()
    def splat(s,X):  # periodic trilinear
        u=(X@s.fr.T)*s.dim; i=np.floor(u).astype(int); f=u-i; g=np.zeros(s.dim)
        for a in np.ndindex(2,2,2): a=np.array(a); w=np.prod(np.where(a,f,1-f),1); np.add.at(g,tuple(((i+a)%s.dim).T),w)
        return g*1.5**3/s.vox
    def overlap(s,X):
        """clash volume / molecule volume for every centre t on the grid"""
        A=np.fft.rfftn(s.splat(X)); tot=np.zeros(len(s.T)); V=len(X)*1.5**3
        g0=s.splat(X); self_=((g0*g0).sum()*s.vox)/V
        for r,t in s.ops:
            if np.allclose(r,np.eye(3)) and np.allclose(t%1,0): continue
            if np.allclose(r,np.eye(3)): B=A; 
            else: B=np.fft.rfftn(s.splat(X@s.fr.T@r.T@s.orth.T))
            C=np.fft.irfftn(np.conj(A)*B,s.dim)*s.vox/V   # C(d)=sum A(x)B(x+d) ; mate at (r-1)t+tr  -> overlap at d=-shift
            d=-(s.T/s.dim@(r-np.eye(3)).T+t); k=np.rint(d*s.dim).astype(int)%s.dim; tot+=C[tuple(k.T)]
        return tot/2, self_
F=[Form(f) for f in FM]; X0=None
def one(e):
    O=Rot.from_quat(e).as_matrix(); out=[]
    for f,q in zip(F,Qn):
        o,s=f.overlap(X0@(q@O).T); out+= [o.min() if len(f.ops)>1 else 0,s]
    return out
def trueO(): # outline facing in common frame: x_4lzt = R(193l->4lzt) y
    return FM[5]['R']

"""dm.py : classical density modification on 32 copies at once; field = phase information the modified map adds"""
import sys; sys.path[:0]=['/home/user/pk/code','/home/user/ed/code','/home/user/feas','/home/user/mod','/home/user/sp']
import numpy as np,ctypes,pickle; from scipy import fft as sf; from feas import ops,Crystal; from gate import *; from vec import Eng,energies,R_
from search2 import Cor
_f=ctypes.CDLL('/home/user/sp/fsweep.so'); _tab=np.load('/home/user/ed/sig2tab.npy')
def fsweep(E,z,T,field,seed):
    X=np.ascontiguousarray(z.real,np.float32).copy();Y=np.ascontiguousarray(z.imag,np.float32).copy(); T=np.asarray(T,np.float32); Tl=np.ascontiguousarray(np.repeat(T[:,None],R_,1)); g=np.zeros(len(T),np.float32); ex=np.ascontiguousarray(field.real,np.float32);ey=np.ascontiguousarray(field.imag,np.float32); a=np.zeros(E.n);b=np.zeros(E.n); p=lambda x:x.ctypes.data_as(ctypes.c_void_p)
    _f.sweep(E.n,p(E.cen),*[p(x) for x in E.a],p(X),p(Y),len(T),p(Tl),p(g),p(_tab),ctypes.c_uint64(seed),p(ex),p(ey),p(a),p(b),10**9); return X+1j*Y
class DM:
    def __init__(s,P,o,sg,solv,hist=None,step=1.15,dmin=3.,sm=4.):
        H=P['Hu'];B=P['B'];cell=1/np.linalg.norm(B,axis=0); s.N=[sf.next_fast_len(int(np.ceil(c/step/4))*4) for c in cell]; s.N=[n+(-n)%4 for n in s.N]; s.o=o; s.H=H; N=np.array(s.N); s.solv=solv
        s.off=P['off']; pos=[];ref=[];ph=[];cj=[]   # all symmetry mates: F(hR)=F(h) exp(-2 pi i h.t)
        seen={}
        for R,t in ops(sg):
            K=H@R
            for sgn in (1,-1):
                for i,k in enumerate(K*sgn):
                    if k[2]<0: continue
                    q=tuple(np.mod(k,N)); 
                    if q in seen: continue
                    seen[q]=1; pos.append(q);ref.append(i);cj.append(sgn<0);ph.append(np.exp(-2j*np.pi*(H[i]@t)))
        s.pos=np.ravel_multi_index(np.array(pos).T,(s.N[0],s.N[1],s.N[2]//2+1)); s.ref=np.array(ref);s.cj=np.array(cj);s.ph=np.array(ph)
        # one representative position per unique reflection for the way back (z<0 handled through its Friedel mate)
        s.back=np.full(len(H),-1); 
        for a,(i,c) in enumerate(zip(s.ref,s.cj)):
            if s.back[i]<0: s.back[i]=a
        s.sh=(s.N[0],s.N[1],s.N[2]//2+1); fx=[np.fft.fftfreq(s.N[0])*s.N[0],np.fft.fftfreq(s.N[1])*s.N[1],np.arange(s.N[2]//2+1)]; g=np.stack(np.meshgrid(*fx,indexing='ij'),-1).reshape(-1,3); q2=((g@B.T)**2).sum(1).reshape(s.sh); s.G=np.exp(-2*np.pi**2*sm**2*q2).astype(np.float32)
        s.F=P['F'];s.good=P['good'];s.cenf=np.exp(2j*np.pi*0*s.off); s.offp=np.exp(1j*2*np.pi*s.off); s.hist=hist
        s.inn=np.zeros(len(H),bool); s.inn[o]=True
        q=np.linalg.norm(H@B.T,axis=1); s.bin=np.digitize(q,np.quantile(q[s.good],np.linspace(0,1,9)[1:-1]))
    def maps(s,f):   # f: nu x C complex structure factors (feas phase convention: stored phase = true - 2 pi off)
        C=f.shape[1]; v=(f*s.offp[:,None])[s.ref]*s.ph[:,None]; v=np.where(s.cj[:,None],v.conj(),v); A=np.zeros((C,np.prod(s.sh)),np.complex64); A[:,s.pos]=v.T.conj(); return sf.irfftn(A.reshape((C,)+s.sh),s=s.N,axes=(1,2,3),workers=1)
    def sfs(s,r):
        A=sf.rfftn(r,axes=(1,2,3),workers=1).reshape(len(r),-1)[:,s.pos[s.back]].conj().T; b=s.back; v=np.where(s.cj[b][:,None],A.conj(),A)*s.ph[b][:,None].conj(); return v*s.offp[:,None].conj()
    def mask(s,r):
        a=sf.irfftn(sf.rfftn(r*r,axes=(1,2,3),workers=1)*s.G,s=s.N,axes=(1,2,3),workers=1); return a>np.quantile(a[:,::2,::2,::2].reshape(len(r),-1),s.solv,axis=1)[:,None,None,None],a
    def modify(s,z,full=False):
        f=np.zeros((len(s.H),z.shape[1]),complex); f[s.o]=s.F[s.o][:,None]*z; r=s.maps(f); r/=r.std((1,2,3),keepdims=True); m,a=s.mask(r); w=np.empty_like(r)
        for c in range(len(r)):
            x=r[c];k=m[c]; y=np.full_like(x,x[~k].mean()); v=x[k]
            if s.hist is None: y[k]=np.maximum(v,-.5)
            else: y[k]=np.interp(v,np.quantile(v[::3],np.linspace(0,1,101)),s.hist)
            w[c]=y
        g=s.sfs(w); return f,g,(a.std((1,2,3))/a.mean((1,2,3)))
    def field(s,z):
        """new phase information only: the part of the modified map already present in the input is removed per resolution shell"""
        f,g,con=s.modify(z); fo=f[s.o];go=g[s.o]; gam=(go*fo.conj()).real.sum(0)/(abs(fo)**2).sum(0); d=go-gam*fo; h=d*s.F[s.o][:,None]; h/=np.sqrt((abs(h)**2).mean(0)); return h,s.free(g),con
    def free(s,g):
        k=s.good&~s.inn; a=abs(g[k]); b=s.F[k]; bi=s.bin[k]; out=0;n=0
        for t in np.unique(bi):
            j=bi==t
            if j.sum()<40: continue
            x=a[j]-a[j].mean(0);y=b[j]-b[j].mean(); out=out+(x*y[:,None]).sum(0)/np.sqrt((x*x).sum(0)*(y*y).sum())*j.sum(); n+=j.sum()
        return out/max(n,1)
def hist_from(pdb,sg,dmin=3.,frac=None,solv=.4,nfam=1024):
    """density quantiles inside the protein region of a calculated map made from its strongest reflections"""
    z=Crystal(pdb,sg,dmin,200); 
    P=dict(Hu=z.Hu,B=z.B,F=abs(z.F),good=np.ones(len(z.Hu),bool),off=np.zeros(len(z.Hu))); e=np.argsort(-abs(z.F))[:nfam]; d=DM(P,e,sg,solv); f=np.where(np.isin(np.arange(len(z.F)),e),z.F,0)[:,None]; r=d.maps(f); r/=r.std(); m,_=d.mask(r); return np.quantile(r[m],np.linspace(0,1,101))

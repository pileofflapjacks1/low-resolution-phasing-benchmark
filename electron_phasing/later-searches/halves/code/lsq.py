"""lsq.py : least-squares engine on the same reflections and weights as the old search"""
import sys; sys.path[:0]=['/home/user/cg','/home/user/sp','/home/user/pk/code','/home/user/ed/code']; from beam5 import *; import ctypes,gemmi,sspence.response as RS
_g=ctypes.CDLL('/home/user/sc/gs.so'); L16=16; _p=lambda x:x.ctypes.data_as(ctypes.c_void_p); _f=lambda x:np.ascontiguousarray(x,np.float32)
class LS:
    def __init__(s,a,P,o,scr=False):
        if scr: a=RS.permuted(a,RS.shuffle(a,170001818+1,1))
        assert (a['hkl']==P['Hu']).all(); g=RS.derivatives(a)[0]; w,mu,m=RS.weights(a); w=w*~a['free']; nf=len(a['fe']); q0=(w*(a['y']-mu)**2).sum()/((w>0).sum()-nf)
        pos=-np.ones(nf,int); pos[o]=np.arange(len(o)); u=pos[a['e_u']]; ok=(u>=0).all(1)&(u[:,0]!=u[:,1])&(u[:,1]!=u[:,2])&(u[:,0]!=u[:,2])&(w[a['e_row']]>0); u=u[ok]; sg=a['e_s'][ok].astype(float); b=np.where(P['cen'],a['cbase'],0.)[o]; K=a['C'][ok]*np.exp(1j*(a['e_const'][ok]+(sg*b[u]).sum(1))); r=a['e_row'][ok]; k=np.argsort(r,kind='stable'); u,sg,K,r=u[k],sg[k],K[k],r[k]; R,ri=np.unique(r,return_inverse=True)
        ms=m*a['scale']; B=a['base']*a['scale']/np.maximum(ms,1e-30)*1.; W=w/q0*ms**2; F,fi=np.unique(a['orb'][R],return_inverse=True); den=np.bincount(a['orb'],W*B*B,nf)[F]
        s.n,s.ne,s.nr,s.nf=len(o),len(u),len(R),len(F); s.cen=np.ascontiguousarray(P['cen'][o],np.uint8); sc=1.; s.D=_f(sum(np.bincount(u[:,i],W[R][ri]*abs(K)**2/2,s.n) for i in range(3))); s.args=[np.ascontiguousarray(u,np.int32),_f(sg),_f(K.real),_f(K.imag),np.searchsorted(ri,np.arange(s.nr+1)).astype(np.int64),fi.astype(np.int32),_f(g[R]),_f(W[R]),_f(B[R]),_f(1/np.maximum(den,1e-30))]; s.o=o
    def anneal(s,z,T,fr,ka,seed):
        X=_f(z.real).copy();Y=_f(z.imag).copy();T=_f(T);fr=_f(np.broadcast_to(fr,T.shape)).copy();L=np.zeros(L16,np.float32);V=np.zeros(L16,np.float32)
        _g.anneal(s.n,s.ne,s.nr,s.nf,_p(s.cen),*[_p(x) for x in s.args],_p(s.D),_p(X),_p(Y),ctypes.c_float(ka),len(T),_p(T),_p(fr),_p(_tab),ctypes.c_uint64(seed),_p(L),_p(V)); return X+1j*Y,L.astype(float),V.astype(float)
    def val(s,z): return s.anneal(z,np.zeros(0),np.zeros(0),1.,1)[1:]
_tab=_f(np.load('/home/user/ed/sig2tab.npy'))
def load(apk,wpk,scr=False,n=1024):
    a=pickle.load(open(apk,'rb')); P=pickle.load(open(wpk,'rb')); o=ordering(P,n); o=o[np.isin(o,P['tri'][abs(P['W'])>0])]; E=Eng(P,o); return P,o,E,LS(a,P,o,scr)
def G(L,V): return np.where(L>0,L*L/2/np.maximum(V,1e-9),0)

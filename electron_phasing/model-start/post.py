"""post.py : posterior mean phases. log posterior = Q/T + sum kappa cos(phi - phi_model); T is the noise temperature of the weights"""
from t2 import *
_p=ctypes.CDLL('/home/user/mod/psweep.so'); _tab=np.load('/home/user/ed/sig2tab.npy')
def sample(E,T,field,sweeps,burn,seed,z0=None):
    """field: complex per phase, prior kappa*exp(i phi_model). returns mean of exp(i phi) and final copies"""
    z=E.rand(seed) if z0 is None else z0; X=np.ascontiguousarray(z.real,np.float32).copy();Y=np.ascontiguousarray(z.imag,np.float32).copy(); Tl=np.full((sweeps,R_),T,np.float32); g=np.zeros(sweeps,np.float32); ex=(T*field.real).astype(np.float32).copy();ey=(T*field.imag).astype(np.float32).copy(); a=np.zeros(E.n);b=np.zeros(E.n); p=lambda x:x.ctypes.data_as(ctypes.c_void_p)
    _p.sweep(E.n,p(E.cen),*[p(x) for x in E.a],p(X),p(Y),sweeps,p(Tl),p(g),p(_tab),ctypes.c_uint64(seed),p(ex),p(ey),p(a),p(b),burn); return (a+1j*b)/(R_*(sweeps-burn)),X+1j*Y
def evals(P,F):
    H=P['Hu'];q=np.linalg.norm(H@Bm.T,axis=1); eps=np.where((H[:,0]==0)&(H[:,2]==0),2.,1.); I=abs(F)**2/eps; m=(abs(F)>0)&P['good']; b=np.digitize(q,np.quantile(q[m],np.linspace(0,1,13)[1:-1])); return np.sqrt(I/np.maximum(np.bincount(b,I*m,12)/np.bincount(b,m,12),1e-30)[b]),b
def prior(P,f,scale=1.):
    """Sim-type weights: sigmaA per resolution group from amplitudes only"""
    Eo,b=evals(P,P['F']);Ec,_=evals(P,f); m=P['good']&(abs(f)>0); g=b//3; s=np.zeros(4)
    for k in range(4): j=m&(g==k); s[k]=np.sqrt(np.clip(np.corrcoef(Eo[j]**2,Ec[j]**2)[0,1],.0,.9))
    sa=s[g]*scale; k=2*Eo*Ec*sa/(1-sa**2); k=np.where(P['cen'],k/2,k)*m; return np.minimum(k,20)*np.exp(1j*np.angle(f)),s
from scipy.special import i1e,i0e
def fom(field,cen): k=abs(field); return np.where(cen,np.tanh(k),i1e(k)/i0e(k))*np.exp(1j*np.angle(field))
def mapcc(m,J): return float(cc(J.H,J.F*m,J.T)[0])
def werr(m,J):
    H=J.H; _,s=cc(H,J.F*m,J.T); return float(np.average(np.degrees(abs(np.angle(m*J.T.conj()*np.exp(2j*np.pi*(H@np.array(s)))))),weights=J.F))
if __name__=='__main__':
    half=sys.argv[1]; P=pickle.load(open('/home/user/ed/out/%s_ob.pkl'%half,'rb')); n=int(sys.argv[2]); o=ordering(P,n); J=Judge(P,o); E=Eng(P,o); Es=Eng(scramble(P,5),o); print(half,'loc',E.loc)
    for nm in sys.argv[3:]:
        fn,lo,hi=nm.split(':'); mod=read(fn,int(lo),int(hi)); L=place(P,mod,nrot=6000,ntop=16); f=phases(P,mod,*L[0][1:]); fld,sa=prior(P,f); fld=fld[o]; m0=fom(fld,P['cen'][o]); print(nm,'fit %.3f'%L[0][0],'sigmaA',sa.round(2),'| model only: cc %.3f err %.1f'%(mapcc(m0,J),werr(m0,J)),flush=True)
        for T in (2.5,):
            m,z=sample(E,T,fld,500,150,3); ms,_=sample(Es,T,fld,500,150,3); print('   T %.1f combined cc %.3f err %.1f | scrambled cc %.3f err %.1f'%(T,mapcc(m,J),werr(m,J),mapcc(ms,J),werr(ms,J)),flush=True)

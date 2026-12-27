"""run.py name ncryst deg kappa nref seed starts/32 [dmin] : simulate, search from random phases, judge"""
from vec import *; from feas import *; import time
from pipe import ordering
SETS=dict(mt=('9quh.ent','P212121',300),ct=('9ors.ent','P21',200),lt=('9orz.ent','P43212',200),dp=('9fyh.ent','P21',300),cr=('pdb9pis.ent','P21',200),ly=('7skw.ent','P1',300),pk=('7skx.ent','P43212',300))
class Cor:
    """map correlation maximised over origin by FFT; symmetry-expanded"""
    def __init__(s,z,o):
        inv=-np.ones(z.nu,int);inv[o]=np.arange(len(o)); m=inv[z.ui]>=0; s.H=z.H[m];s.i=inv[z.ui[m]];s.s=z.s[m];s.d=z.d[m]; s.F2=abs(z.F[o][s.i])**2; s.g=tuple(int(2**np.ceil(np.log2(4*x+2))) for x in np.abs(s.H).max(0)); s.t=np.exp(1j*z.phi[o]); 
    def one(s,p,sign=1):
        A=np.zeros(s.g,complex); d=p[s.i]*s.t[s.i].conj() if sign>0 else p[s.i]*s.t[s.i]*np.exp(4j*np.pi*s.d*s.s); d=np.where(s.s>0,d,d.conj()); np.add.at(A,tuple((s.H%np.array(s.g)).T),s.F2*d); return np.fft.fftn(A).real.max()/s.F2.sum()
def relax(E,z,o,T=.3):
    x=np.repeat(np.exp(1j*z.phi[o])[:,None],32,1); return E.quench(E.run(x,np.full(150,T*E.loc),1),T*E.loc,2)
def job(a):
    s,sw=a; z0=G['E'].run(G['E'].rand(s),np.linspace(1.5,.5,sw)*G['E'].loc,s); z0=G['E'].quench(z0,.45*G['E'].loc,s+1); return energies(G['E'],z0),z0
G={}
if __name__=='__main__':
    from multiprocessing import get_context
    nm,nc,deg,kap,nref,seed,ns=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]),int(sys.argv[5]),int(sys.argv[6]),int(sys.argv[7]); dm=float(sys.argv[8]) if len(sys.argv)>8 else 2.0
    t=time.time(); f,sg,kv=SETS[nm]; z=Crystal(f,sg,dm,kv); nm_=float(sys.argv[9]) if len(sys.argv)>9 else 1.; fam=None
    if nm not in('cr','ly'): fam=np.zeros(z.nu,bool); fam[np.argsort(-abs(z.F)*z.keep)[:int(1.3*nref)]]=True
    P=simulate(z,nc,deg,dm,kap,seed,fams=fam,nmul=nm_); o=ordering(P,nref); zs=zscore(P,z.phi,o); G['E']=E=Eng(P,o); C=Cor(z,o); x=relax(E,z,o); e=energies(E,x); i=e.argmax()
    head=f"{nm} {nc}x{deg:g}deg {dm}A noise x{nm_:g} kappa {kap} n {nref} seed {seed}: phases {z.keep.sum()} obs {P['nobs']} mult {P['mult'][P['mult']>0].mean():.1f} terms {zs[1]} true z {zs[0]:.1f} | relaxed truth {e[i]:.0f} cc {C.one(x[:,i]):.2f}"
    if ns:
        with get_context('fork').Pool(4) as p: R=p.map(job,[(seed*100+10*s,1500) for s in range(ns)],chunksize=1)
        e=np.concatenate([r[0] for r in R]);X=np.concatenate([r[1] for r in R],1); q=np.argsort(-e)[:6]; cc_=[max(C.one(X[:,k]),C.one(X[:,k].conj())) for k in q]; head+=f" | search {len(e)} starts top {e[q[0]]:.0f} median {np.median(e):.0f} cc {np.round(cc_,2).tolist()}"
    print(head,round(time.time()-t),'s',flush=True)

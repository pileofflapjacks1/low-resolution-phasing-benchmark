"""beam.py weights ref order|'peel' n0 starts/32 keep rank(fresh|total) seed [scr] : grow a large population of core candidates shell by shell, pruning on the newly added links"""
import sys; sys.path[:0]=['/home/user/sp','/home/user/pk/code','/home/user/cg']; from gate import *; from joint import cc; from vec import Eng,energies,R_; from search2 import Cor; from dm import fsweep; from multiprocessing import get_context; import time
FH=.80;FE=.95;FS=.5
def cal(E):
    """temperatures at which random starts reach a given fraction of their settled score (no known phases)"""
    Ts=np.array([2.,1.5,1.2,1.,.8,.65,.5,.4,.3,.2,.12,.07,.04]); z=E.rand(1); en=[]
    for T in Ts: z=E.run(z,np.full(80,T)*E.loc,int(1000*T)+1); en.append(energies(E,z).mean())
    q=energies(E,E.quench(z,.04*E.loc,2)).mean(); f=np.maximum.accumulate(np.array(en)/q); return lambda x: float(np.interp(x,f,Ts))*E.loc
def first(a): s,n=a; E=S[n]; h=E.T; z=E.quench(E.run(E.rand(s),np.linspace(h(.4),h(FE),400),s),h(FE),s+1); return energies(E,z),z.astype(np.complex64)
def step(a):
    z,n,m,s=a; E=S[m]; h=E.T; y=E.rand(s); y[:n]=z; f=E.cen; E.cen=np.where(np.arange(m)<n,2,f).astype(np.uint8); zz=np.zeros((m,R_)); y=fsweep(E,y,np.linspace(h(FS),h(FE),50),zz,s); E.cen=f; y=E.quench(E.run(y,np.linspace(h(FH),h(FE),NS),s+1),h(FE),s+2); e=energies(E,y); return e,e,y.astype(np.complex64)
NS=40;KM=256
def hold(a):
    z,m,s=a; E=S[m]; h=E.T; y=E.quench(E.run(z,np.linspace(h(FH),h(FE),2*NS),s),h(FE),s+1); return energies(E,y),y.astype(np.complex64)

def keep(m,n0,K): return max(KM,int(K*(n0/m)**.7)) if m<600 else (KM if m<1024 else 256)
S={}
def load(fn,scr):
    if fn.startswith('crambin:'):
        sys.path.insert(0,'/mnt/project-files/electron-phasing/rounds'); from bench import crambin; return crambin(fn[8:],scr)[0]
    P=pickle.load(open(fn,'rb')); return scramble(P,5) if scr else P
from order2 import order2
class J3:
    def __init__(s,P,o,ref):
        if ref=='none': s.J=0; return
        if ref=='crambin':
            from vec import Judge; s.J=Judge(P,o); s.F=P['F'][o]; s.mu=np.ones(len(o)); s.H=P['Hu'][o]; s.sh=None
        else: dm=1/np.linalg.norm(P['Hu']@P['B'].T,axis=1).max(); phi,Fc,ok=truth(P,dm*.97,ref); s.J=None; s.C=Cor(P,o,phi,Fc); s.F=s.C.F;s.mu=s.C.mu;s.sh=s.C.sh
    def one(s,p): return np.nan if s.J is 0 else s.C.one(p) if s.J is None else float(s.J(p[:,None])[0])
    def err(s,p): return np.nan if s.J is 0 else s.C.err(p) if s.J is None else -1
    def agree(s,a,b):
        if s.J is 0: return np.nan
        if s.J is None: w=s.mu*s.F**2; return max(abs((w*(a.conj()*b).real*x).sum()) for x in s.sh)/w.sum()
        return float(cc(s.H,s.F*a,s.F*b)[0])
if __name__=='__main__':
    fn,ref,od,n0,ns,K,rk,seed=sys.argv[1],sys.argv[2],sys.argv[3],int(sys.argv[4]),int(sys.argv[5]),int(sys.argv[6]),sys.argv[7],int(sys.argv[8]); P=load(fn,'scr' in sys.argv); o=ordering(P,1024) if od=='peel' else order2(dict(P,pw=np.abs(P['W'])) if od=='absW' else P)[0]; n=n0; L=[n0]
    while L[-1]<1024: L.append(min(1024,int(L[-1]*1.3)))
    t=time.time(); x=[a for a in sys.argv if a.startswith('set=')]
    if x: FH,FE,FS,NS,KM=[float(v) for v in x[0][4:].split(",")]; NS=int(NS);KM=int(KM)
    FIN=3 if 'fin' in sys.argv else 0
    for m in L: S[m]=Eng(P,o[:m]); S[m].T=cal(S[m])
    print('hold/loc',*['%d:%.2f'%(m,S[m].T(FH)/S[m].loc) for m in L],round(time.time()-t),'s',flush=True)
    def rep(m,Z,e):
        C=J3(P,o[:m],ref); k=np.random.default_rng(0).permutation(Z.shape[1])[:(2048 if ref!='crambin' else 256)]; c=np.array([C.one(Z[:,i]) for i in k]); print(m,'kept',Z.shape[1],'score %.0f'%e.max(),'cc: mean %.3f top %.2f, >=.5: %.2f%%, cc of best score %.2f'%(c.mean(),c.max(),100*(c>=.5).mean(),C.one(Z[:,e.argmax()])),round(time.time()-t),'s',flush=True)
    with get_context('fork').Pool(4) as p:
        R=p.map(first,[(seed*10**6+10*i,n0) for i in range(ns)],chunksize=8); e=np.concatenate([r[0] for r in R]);Z=np.concatenate([r[1] for r in R],1); k=np.argsort(-e)[:K]; Z=Z[:,k]; print(sys.argv[1:]); rep(n0,Z,e[k])
        for n,m in zip(L[:-1],L[1:]):
            q=np.random.default_rng(m).permutation(np.tile(np.arange(Z.shape[1]),2)); q=q[:len(q)//32*32]; R=p.map(step,[(Z[:,q[i:i+32]],n,m,seed*10**6+m*1000+i) for i in range(0,len(q),32)],chunksize=2); fr=np.concatenate([r[0] for r in R]);e=np.concatenate([r[1] for r in R]);Z=np.concatenate([r[2] for r in R],1); kk=keep(m,n0,K); k=np.argsort(-(fr if rk=='fresh' else e))[:kk]; Z=Z[:,k]; rep(m,Z,e[k])
        for r in range(FIN):  # longer holding at the full size
            q=np.random.default_rng(r).permutation(np.tile(np.arange(Z.shape[1]),2)); R=p.map(hold,[(Z[:,q[i:i+32]],m,seed*10**6+9*10**5+r*2000+i) for i in range(0,len(q),32)],chunksize=1); e=np.concatenate([x[0] for x in R]);Z=np.concatenate([x[1] for x in R],1); k=np.argsort(-e)[:256]; Z=Z[:,k]; rep(m,Z,e[k])
        # answer chosen without the known structure: highest score at the last size
    j=np.argsort(-e[k]); Z=Z[:,j]; e=e[k][j]; C=J3(P,o[:m],ref); ag=[C.agree(Z[:,0],Z[:,i]) for i in range(min(len(e),128))]
    print('ANSWER',fn.split('/')[-1],'scr' if 'scr' in sys.argv else 'real','seed',seed,'n',m,'score %.0f, median %.0f'%(e[0],np.median(e)),'share of final population agreeing with it (>0.7) %.2f'%np.mean(np.array(ag)>.7),'| map correlation with known structure %.2f, phase error %.0f deg, other hand %.2f'%(C.one(Z[:,0]),C.err(Z[:,0]),C.one(Z[:,0].conj())),round(time.time()-t),'s',flush=True); np.savez(f"/home/user/cg/ans_{fn.split('/')[-1].replace('.pkl','').replace(':','_')}_{'scr' if 'scr' in sys.argv else 'real'}_{od.split('/')[-1][:4]}_{seed}_b5.npz",Z=Z[:,:16],e=e[:16],o=o)

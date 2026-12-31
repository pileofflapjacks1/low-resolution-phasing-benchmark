"""gate 1 on known phases: how small a right core still grows, and how large a core can be searched"""
import sys; sys.path[:0]=['/home/user/sp','/home/user/pk/code']; from gate import *; from vec import Eng,energies,R_; from search2 import Cor; from multiprocessing import get_context; import time
fn,ref,part=sys.argv[1],sys.argv[2],sys.argv[3]; P=pickle.load(open(fn,'rb')); P=scramble(P,5) if 'scr' in sys.argv else P; dm=1/np.linalg.norm(P['Hu']@P['B'].T,axis=1).max(); phi,Fc,ok=truth(P,dm*.97,ref); o=ordering(P,1024) if 'o2' not in sys.argv else np.load('/home/user/cg/o2.npy'); t=time.time()
def sub(n): return Eng(P,o[:n]),Cor(P,o[:n],phi,Fc)
def ladder(E0):
    a=[];n=E0
    while n<1024: n=min(1024,int(n*1.35)); a.append(n)
    return a
def grow(z,n0,seed,Thold=.8):
    """add reflections in shells; the new ones settle in the field of the old, then all relax"""
    n=n0
    for m in ladder(n0):
        E=G[m]; y=E.rand(seed+m); y[:n]=z; f=E.cen.copy(); E.cen=np.where(np.arange(m)<n,2,E.cen).astype(np.uint8); keep=E.cen
        y=fsw(E,y,np.linspace(1.5,.4,60)*E.loc,seed); E.cen=f; y=E.run(y,np.linspace(Thold,.3,60)*E.loc,seed+1); z=y;n=m
    return z
def fsw(E,z,T,seed):   # psweep skips entries marked 2
    from dm import fsweep; return fsweep(E,z,T,np.zeros((E.n,R_)),seed)
if part=='grow':
    N=[32,48,64,96,128,192,256]; G={m:Eng(P,o[:m]) for n in N for m in ladder(n)}; C=Cor(P,o,phi,Fc)
    for n in N:
        s=f'core {n}: '
        for sd in (0,40,55):
            r=np.random.default_rng(1); tr=np.repeat(np.exp(1j*phi[o[:n]])[:,None],32,1); c=P['cen'][o[:n]][:,None]; z=np.where(c,tr*np.where(r.random(tr.shape)<sd/180,-1,1),tr*np.exp(1j*r.normal(size=tr.shape)*np.radians(sd*1.25))); z=grow(z,n,n*10+sd); q=np.array([C.one(z[:,i]) for i in range(32)]); s+=f'right core +{sd} deg: {(q>.5).sum()}/32 '
        print(s,round(time.time()-t),'s',flush=True)
else:
    def job(a):
        n,s=a; E,C=S[n]; z=E.run(E.rand(s),np.linspace(2.,.3,G['sw'])*E.loc,s); z=E.quench(z,.3*E.loc,s+1); return energies(E,z),np.array([C.one(z[:,i]) for i in range(32)])
    G=dict(sw=600); N=list(map(int,sys.argv[4].split(','))); S={n:sub(n) for n in N}
    with get_context('fork').Pool(int(sys.argv[5])) as p:
        for n in N:
            t1=time.time(); R=p.map(job,[(n,1000*n+10*i) for i in range(int(sys.argv[6]))],chunksize=2); e=np.concatenate([r[0] for r in R]);c=np.concatenate([r[1] for r in R]); k=np.argsort(-e); E,C=S[n]; tr=np.repeat(np.exp(1j*phi[o[:n]])[:,None],32,1); x=E.quench(E.run(tr,np.full(100,.3*E.loc),1),.3*E.loc,2); et=energies(E,x); ct=np.median([C.one(x[:,i]) for i in range(32)])
            w=np.where(c[k]>=.5)[0]; print(fn.split('/')[-1],'scr' if 'scr' in sys.argv else '','core',n,'links',len(E.a[1])//3,'exact right score %.0f, relaxed %.0f (cc %.2f)'%(energies(E,tr)[0],np.median(et),ct),'| search',len(e),'best %.0f median %.0f'%(e.max(),np.median(e)),'cc of best %.2f'%c[k[0]],'right-like %d, first at rank %s'%((c>=.5).sum(),w[0] if len(w) else None),'best cc %.2f'%c.max(),'mean cc top100 %.3f'%c[k[:100]].mean(),round(time.time()-t1),'s',flush=True)

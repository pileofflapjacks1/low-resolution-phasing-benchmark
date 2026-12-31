"""beam.py weights ref order|'peel' n0 starts/32 keep rank(fresh|total) seed [scr] : grow a large population of core candidates shell by shell, pruning on the newly added links"""
import sys; sys.path[:0]=['/home/user/sp','/home/user/pk/code','/home/user/cg']; from gate import *; from vec import Eng,energies,R_; from search2 import Cor; from dm import fsweep; from multiprocessing import get_context; import time
def first(a): s,n=a; E=S[n]; z=E.quench(E.run(E.rand(s),np.linspace(2.,.3,400)*E.loc,s),.3*E.loc,s+1); return energies(E,z),z.astype(np.complex64)
def step(a):
    z,n,m,s=a; E=S[m]; y=E.rand(s); y[:n]=z; f=E.cen; E.cen=np.where(np.arange(m)<n,2,f).astype(np.uint8); zz=np.zeros((m,R_)); y=fsweep(E,y,np.linspace(1.5,.3,50)*E.loc,zz,s); E.cen=f; fr=energies(E,y)-energies(S[n],y[:n]); y=E.run(y,np.linspace(.8,.3,40)*E.loc,s+1); return fr,energies(E,y),y.astype(np.complex64)
S={}
if __name__=='__main__':
    fn,ref,od,n0,ns,K,rk,seed=sys.argv[1],sys.argv[2],sys.argv[3],int(sys.argv[4]),int(sys.argv[5]),int(sys.argv[6]),sys.argv[7],int(sys.argv[8]); P=pickle.load(open(fn,'rb')); P=scramble(P,5) if 'scr' in sys.argv else P; o=ordering(P,1024) if od=='peel' else np.load(od); n=n0; L=[n0]
    while L[-1]<1024: L.append(min(1024,int(L[-1]*1.3)))
    for m in L: S[m]=Eng(P,o[:m])
    dm=1/np.linalg.norm(P['Hu']@P['B'].T,axis=1).max(); phi,Fc,ok=truth(P,dm*.97,ref); t=time.time()
    def rep(m,Z,e):
        C=Cor(P,o[:m],phi,Fc); k=np.random.default_rng(0).permutation(Z.shape[1])[:2048]; c=np.array([C.one(Z[:,i]) for i in k]); print(m,'kept',Z.shape[1],'score %.0f'%e.max(),'cc: mean %.3f top %.2f, >=.5: %.2f%%, cc of best score %.2f'%(c.mean(),c.max(),100*(c>=.5).mean(),C.one(Z[:,e.argmax()])),round(time.time()-t),'s',flush=True)
    with get_context('fork').Pool(4) as p:
        R=p.map(first,[(seed*10**6+10*i,n0) for i in range(ns)],chunksize=8); e=np.concatenate([r[0] for r in R]);Z=np.concatenate([r[1] for r in R],1); k=np.argsort(-e)[:K]; Z=Z[:,k]; print(sys.argv[1:]); rep(n0,Z,e[k])
        for n,m in zip(L[:-1],L[1:]):
            q=np.random.default_rng(m).permutation(np.tile(np.arange(Z.shape[1]),2 if m>600 else max(1,K*2//Z.shape[1]))); q=q[:len(q)//32*32]; R=p.map(step,[(Z[:,q[i:i+32]],n,m,seed*10**6+m*1000+i) for i in range(0,len(q),32)],chunksize=2); fr=np.concatenate([r[0] for r in R]);e=np.concatenate([r[1] for r in R]);Z=np.concatenate([r[2] for r in R],1); kk=max(256,int(K*(n0/m)**.7)) if m<600 else 256; k=np.argsort(-(fr if rk=='fresh' else e))[:kk]; Z=Z[:,k]; rep(m,Z,e[k])
        # answer chosen without the known structure: highest score at the last size
    j=np.argsort(-e[k]); Z=Z[:,j]; e=e[k][j]; C=Cor(P,o[:m],phi,Fc); a=C.F*0+1; w=C.mu*C.F**2; ag=[max(abs((w*(Z[:,0].conj()*Z[:,i]).real*s_).sum()) for s_ in C.sh)/w.sum() for i in range(len(e))]
    print('ANSWER',fn.split('/')[-1],'scr' if 'scr' in sys.argv else 'real','seed',seed,'n',m,'score %.0f, median %.0f'%(e[0],np.median(e)),'share of final population agreeing with it (>0.7) %.2f'%np.mean(np.array(ag)>.7),'| map correlation with known structure %.2f, phase error %.0f deg, other hand %.2f'%(C.one(Z[:,0]),C.err(Z[:,0]),C.one(Z[:,0].conj())),round(time.time()-t),'s',flush=True); np.savez(f"/home/user/cg/ans_{fn.split('/')[-1][:-4]}_{'scr' if 'scr' in sys.argv else 'real'}_{od.split('/')[-1][:4]}_{seed}.npz",Z=Z[:,:16],e=e[:16],o=o)

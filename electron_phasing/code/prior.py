"""Add the classical triplet prior (positive atoms: Cochran 1955) to the three-beam terms. Bayesian: log-posterior = Q + sum kappa cos(triplet).
No structure used: kappa from measured |E| and the known atom count."""
import sys; sys.path.insert(0,'/home/user/ed/code'); from joint import *
from phase import sym_p21
def evalues(P,d):
    F=P['F']; H=P['Hu']; eps=np.where((H[:,0]==0)&(H[:,2]==0),2.,1.); o=np.argsort(d); I=F**2/eps; k=np.linspace(0,len(o),13).astype(int); xs=[];ys=[]
    for a,b in zip(k[:-1],k[1:]): xs.append(np.mean(1/d[o[a:b]]**2)); ys.append(np.log(I[o[a:b]].mean()))
    x=1/d**2; o2=np.argsort(xs); m=np.interp(x,np.array(xs)[o2],np.array(ys)[o2]); return np.sqrt(I/np.exp(m))
def cochran(P,order,E,Neq,kmin=.05):
    """all triplets among the chosen reflections, over symmetry mates, as signed terms"""
    H=P['Hu'][order]; n=len(order); Q=np.vstack([H,H*[-1,1,-1],-H,-H*[-1,1,-1]]); hu,key,s,d=sym_p21(Q); ku={int(k):i for i,k in enumerate(sym_p21(H)[1])}; idx=np.array([ku[int(k)] for k in key]); u,first=np.unique(Q,axis=0,return_index=True); Q=Q[first];idx=idx[first];s=s[first];d=d[first]
    N=np.abs(Q).max(0); tab=-np.ones(6*N+1,int); tab[tuple((Q+3*N).T)]=np.arange(len(Q)); T=[];S=[];K=[]; e=E[order]
    for g in range(n):   # target = unique reflection itself
        G=H[g]; D=G-Q; j=tab[tuple((D+3*N).T)]; m=(j>=0); a=np.where(m)[0]; b=j[a]; k=2*e[g]*e[idx[a]]*e[idx[b]]/np.sqrt(Neq); ok=(k>kmin)&(a<b); a=a[ok];b=b[ok];k=k[ok]; ok=(idx[a]!=idx[b])&(idx[a]!=g)&(idx[b]!=g); a=a[ok];b=b[ok];k=k[ok]
        gs=sym_p21(H[g:g+1]); T.append(np.c_[idx[a],idx[b],np.full(len(a),g)]); S.append(np.c_[s[a],s[b],np.full(len(a),-1)]); K.append(k*np.exp(2j*np.pi*(d[a]+d[b])))
    T=np.vstack(T);S=np.vstack(S);K=np.concatenate(K)
    # canonical order, merge duplicates: each physical relation is met several times (once per member); keep one copy
    o=np.argsort(T,1); T=np.take_along_axis(T,o,1);S=np.take_along_axis(S,o,1); f=S[:,0]<0; K[f]=K[f].conj(); S[f]*=-1; c=((T[:,0]*n+T[:,1])*n+T[:,2])*4+(S[:,1]>0)*2+(S[:,2]>0); _,i=np.unique(c,return_index=True); return order[T[i]],S[i],K[i]
def merged(P,order,T,S,K,lam=1.):
    Q=dict(P); Q['tri']=np.vstack([P['tri'],T]); Q['sgn']=np.vstack([P['sgn'],S]); Q['W']=np.concatenate([P['W'],lam*K]); return Q
if __name__=='__main__':
    from sspence.response import convert,shuffle
    starts=int(sys.argv[1]); lam=[float(x) for x in sys.argv[3:]]
    for h in sys.argv[2]:
        TT=pickle.load(open('/home/user/ed/out/tab_%s.pkl'%h,'rb')); d,t=convert([TT]); P=topack(d,t); o=d['order'][:1024]; E=evalues(P,d['d']); T,S,K=cochran(P,o,E,800.); F=np.angle(fc('/home/user/ed/ref/pdb9pis.ent',P['Hu'])); th=(S*F[T]).sum(1); c=(K/abs(K)*np.exp(1j*th)).real
        print(h,'prior terms',len(K),'kappa sum',round(abs(K).sum()),'mean true cos by kappa',[(q,round(c[(abs(K)>q)].mean(),3),int((abs(K)>q).sum()),'expected %.2f'%np.mean(abs(K)[abs(K)>q]/2)) for q in(.05,.1,.2,.4,.8)],flush=True)
        for l in lam:
            Q=merged(P,o,T,S,K,l); R=run(Q,o,starts,1500,1); print(h,'lambda',l,[round(r[0]) for r in R[:5]],'median',round(np.median([r[0] for r in R])),'vs structure',[truecc(P,r[1],o) for r in R[:4]],'mirror',truecc(P,R[0][1],o,True),'true-phase',round(score(Q,F,o)),flush=True)

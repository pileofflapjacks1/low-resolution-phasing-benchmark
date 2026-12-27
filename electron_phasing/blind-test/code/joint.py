"""joint.py n starts sweeps seed : search on the combined 40-crystal terms (authors' weights) with my search; measured and scrambled"""
import sys; sys.path[:0]=['/home/user/ed/authors/SSpence-main','/home/user/ed/code']
import pickle; from fast import *; from sspence.run import subset; from truth import fc
def topack(d,t): 
    return dict(nu=len(d['fe']),tri=t['h'].astype(int),sgn=t['p'].astype(int),W=t['c'],pw=abs(t['c'])**2,cen=d['centric'],Hu=d['hkl'].astype(int),F=d['fe'],good=np.ones(len(d['fe']),bool))
def compactn(P,order):
    pos=-np.ones(P['nu'],int); pos[order]=np.arange(len(order)); t=pos[P['tri']]; m=(t>=0).all(1)&(P['tri'][:,0]!=P['tri'][:,1])&(P['tri'][:,1]!=P['tri'][:,2]); t=t[m]; s=P['sgn'][m].astype(float); w=P['W'][m]
    r=np.concatenate([np.c_[t[:,i],t[:,(i+1)%3],t[:,(i+2)%3],s[:,i],s[:,(i+1)%3],s[:,(i+2)%3],np.arange(len(t))] for i in range(3)]); r=r[np.argsort(r[:,0],kind='stable')]
    return (np.searchsorted(r[:,0],np.arange(len(order)+1)).astype(np.int64),r[:,1].astype(np.int64),r[:,2].astype(np.int64),r[:,3].copy(),r[:,4].copy(),r[:,5].copy(),w[r[:,6].astype(int)])
def run(P,order,starts,sweeps,seed,hi=.9,lo=.6,procs=4):
    from multiprocessing import get_context
    arr=compactn(P,order); W=np.abs(arr[-1]);ptr=arr[0]; n=len(order); loc=np.median([W[ptr[i]:ptr[i+1]].max(initial=0) for i in range(n//4)]); Tl=loc*np.r_[np.linspace(hi,lo,sweeps),np.linspace(lo,.02,100)]
    Q={k:P[k] for k in('nu','W','tri','sgn')}
    with get_context('fork').Pool(procs) as p: R=p.map(_run,[(n,P['cen'][order],arr,Tl,seed+i,order,Q) for i in range(starts)],chunksize=1)
    R.sort(key=lambda r:-r[0]); return R
def _run(a):
    import fast; return fast._run(a)
def truecc(P,phi,order,mirror=False): 
    X=P['F'][order]*np.exp(1j*phi[order]); T=fc('/home/user/ed/ref/pdb9pis.ent',P['Hu'][order]); return round(float(cc(P['Hu'][order],X,T.conj() if mirror else T)[0]),3)
if __name__=='__main__':
    n,starts,sweeps,seed=map(int,sys.argv[1:5]); hi,lo=(float(sys.argv[5]),float(sys.argv[6])) if len(sys.argv)>6 else (.9,.6)
    for f in ('AB_auth','ABs_auth'):
        d,t=pickle.load(open('/home/user/ed/out/%s.pkl'%f,'rb')); P=topack(d,t); o=d['order'][:n]; R=run(P,o,starts,sweeps,seed,hi,lo)
        print(f,n,'scores',[round(r[0]) for r in R[:6]],'median',round(np.median([r[0] for r in R])),'top vs structure',truecc(P,R[0][1],o),'mirror',truecc(P,R[0][1],o,True),'2nd',truecc(P,R[1][1],o),flush=True); pickle.dump((o,R[:10]),open('/home/user/ed/out/%s_%d_sol.pkl'%(f,n),'wb'))

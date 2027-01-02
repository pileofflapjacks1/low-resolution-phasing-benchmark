"""t4.py a weights truth ns fr hh frac njobs : hit counts with truth, tuning on fake data and lysozyme only"""
from lsq import *; W='/home/user/sc/w/'; P,o,E,S=load(W+sys.argv[1]+'_a.pkl',W+sys.argv[2]+'.pkl'); t=np.load(W+'truth_%s.npy'%sys.argv[3]); z0=t[:,0]+1j*t[:,1]; w=P['F'][o]*t[:,2]; w/=w.sum(); ns,fr,hh,keep,nj=int(sys.argv[4]),float(sys.argv[5]),float(sys.argv[6]),float(sys.argv[7]),int(sys.argv[8]); h=cal(E); hi,lo=h(.4),h(.95); tag=sys.argv[3]
sh=[np.ones(len(o))]+([np.cos(np.pi*(P['Hu'][o]@np.array(v))).round() for v in ((1,1,0),(0,0,1),(1,1,1))] if 'f0' not in tag else [])
def prune(S,keep):
    K=S.args[2]**2+S.args[3]**2; rp=S.args[4]; ri=np.repeat(np.arange(S.nr),np.diff(rp)); x=S.args[7][ri]*K; k=np.sort(x)[::-1]; th=k[np.searchsorted(np.cumsum(k)/k.sum(),keep)]; m=x>=th
    S.args[0],S.args[1],S.args[2],S.args[3]=np.ascontiguousarray(S.args[0].reshape(-1,3)[m]),np.ascontiguousarray(S.args[1].reshape(-1,3)[m]),S.args[2][m].copy(),S.args[3][m].copy(); S.args[4]=np.searchsorted(ri[m],np.arange(S.nr+1)).astype(np.int64); S.ne=int(m.sum())
if keep<1:
    import copy; S2=copy.copy(S); S2.args=list(S.args); prune(S2,keep)
else: S2=S
def f(s): t=time.time(); z,L,V=S2.anneal(E.rand(s)[:,:16],np.r_[np.linspace(hi*hh,lo,ns),np.linspace(lo,.03*lo,100)],fr,.5,s); z,L,V=S.anneal(z,np.linspace(.3*lo,.03*lo,40),.3,.5,s+1); return G(L,V),max(((w[:,None]*q[:,None]*(z*z0.conj()[:,None])).real.sum(0) for q in sh),key=lambda c:c.max()),time.time()-t
T=time.time()
with get_context('fork').Pool(4) as p: R=p.map(f,[7000+10*i for i in range(nj)],chunksize=1)
g=np.concatenate([r[0] for r in R]);c=np.concatenate([r[1] for r in R]); print(tag,'ns',ns,'fr',fr,'hh',hh,'keep',keep,'starts',len(g),'right',(c>.5).sum(),'median G %.0f best wrong %.0f'%(np.median(g),g[c<.5].max()),'right G',g[c>.5][:5].round(),'job %.0f s total %.0f s'%(np.median([r[2] for r in R]),time.time()-T),flush=True)

"""rank.py name a.pkl weights.pkl pdb SG [ix hand] : KNOWN structure used. Lead of settled right phases over 256 settled random starts, for the old score (ka 0) and least squares"""
import sys; nm,apk,wpk,pdb,sg=sys.argv[1:6]; ix,hand=(int(sys.argv[6]),int(sys.argv[7])) if len(sys.argv)>7 else (0,0); from lsq import *; import truth as T_; from dyn import bmat,fe
P,o,E,S=load(apk,wpk); H=P['Hu'][o]; M=np.array([[0,1,0],[1,0,0],[0,0,-1]]); H1=H@M.T if ix else H; ops=[(np.array(q.rot)/24.,np.array(q.tran)/24.) for q in gemmi.SpaceGroup(sg).operations()]; cell,_,x,e,oc,b=T_.model(pdb); B,_v=bmat(cell); f=x@B; s2=(np.linalg.norm(H1@B.T,axis=1)/2)**2; F=np.zeros(len(H),complex); ff={k:fe(k,s2) for k in set(e)}
for i in range(0,len(f),200):
    A=np.array([ff[k] for k in e[i:i+200]]).T*oc[i:i+200]*np.exp(-np.outer(s2,b[i:i+200]))
    for R,t in ops: F+=(A*np.exp(-2j*np.pi*(H1@(f[i:i+200]@R.T+t).T))).sum(1)
phi=np.angle(F)*(-1 if hand else 1); phi=phi+2*np.pi*P['off'][o] if 'off' in P else phi
z0=np.exp(1j*phi)[:,None]*np.ones(16); c=P['cen'][o]; z0[c]=np.sign(z0[c].real); FO=P['F'][o]; w=FO*abs(F)
cc=lambda z:max(abs((w[:,None]*(z*z0.conj()).real*s[:,None]).sum(0)/w.sum()).tolist() for s in [np.ones(len(o))]) if 0 else (w[:,None]*(z*z0.conj()).real).sum(0)/w.sum()
L,V=S.val(z0); print(nm,'n',len(o),'entries',S.ne,'right phases raw: L %.0f V %.0f best scale %.2f G %.0f'%(L[0],V[0],L[0]/V[0],G(L,V)[0]),flush=True); np.save('/home/user/sc/w/truth_%s.npy'%nm,np.c_[z0[:,0].real,z0[:,0].imag,abs(F)])
h=cal(E); hi,lo=h(.4),h(.95)
def job(a):
    kind,s,ka=a; z=z0 if kind else E.rand(s)[:,:16]; n0=500 if kind else 1500; Ts=np.r_[np.linspace(lo*1.6 if kind else hi,lo,n0),np.linspace(lo,.03*lo,200)]; z,L,V=S.anneal(z,Ts,.3,ka,s); return L,V,cc(z)
with get_context('fork').Pool(4) as p:
    for ka in (0.,.5):
        R=p.map(job,[(1,1,ka)]+[(0,900+i,ka) for i in range(7)],chunksize=1); r=R[0]; L=np.concatenate([x[0] for x in R[1:]]);V=np.concatenate([x[1] for x in R[1:]]); J=lambda L,V:L-ka/2*V; j=J(L,V); q=G(L,V)
        print(nm,'ka',ka,'right settled J %.0f G %.0f scale %.2f stays right %.2f | random J %.0f +- %.1f best %.0f, G %.0f +- %.1f best %.0f, scale %.2f | LEAD J %.1f G %.1f, over best %.0f%%'%(np.median(J(*r[:2])),np.median(G(*r[:2])),np.median(r[0]/r[1]),np.median(r[2]),np.median(j),j.std(),j.max(),np.median(q),q.std(),q.max(),np.median(L/V),(np.median(J(*r[:2]))-np.median(j))/j.std(),(np.median(G(*r[:2]))-np.median(q))/q.std(),100*(np.median(G(*r[:2]))/q.max()-1)),flush=True)

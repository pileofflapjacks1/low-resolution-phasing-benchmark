"""msig.py weights.pkl model.pdb SG [label] : signal of the right phases (known structure used)"""
import sys; sys.path[:0]=['/home/user/cg','/home/user/sp','/home/user/pk/code','/home/user/ed/code']; from beam5 import *; import gemmi,truth as T; from dyn import bmat,fe
fn,pdb,sg=sys.argv[1:4]; P=pickle.load(open(fn,'rb')); o=ordering(P,1024); o=o[np.isin(o,P['tri'][abs(P['W'])>0])]; H=P['Hu'][o]
cell,_,x,e,oc,b=T.model(pdb); B,V=bmat(cell); f=x@B; ops=[(np.array(q.rot)/24.,np.array(q.tran)/24.) for q in gemmi.SpaceGroup(sg).operations()]; s2=(np.linalg.norm(H@B.T,axis=1)/2)**2; F=np.zeros(len(H),complex); ff={k:fe(k,s2) for k in set(e)}
for i in range(0,len(f),200):
    A=np.array([ff[k] for k in e[i:i+200]]).T*oc[i:i+200]*np.exp(-np.outer(s2,b[i:i+200]))
    for R,t in ops: F+=(A*np.exp(-2j*np.pi*(H@(f[i:i+200]@R.T+t).T))).sum(1)
phi=np.angle(F)
if 'off' in P:
    def st(ph): pp=np.zeros(P['nu']); pp[o]=ph; k=np.zeros(P['nu'],bool); k[o]=True; m=k[P['tri']].all(1); return (P['W'][m]*np.exp(1j*(P['sgn'][m]*pp[P['tri'][m]]).sum(1))).real.sum()
    c=[phi+u*2*np.pi*P['off'][o] for u in (1,-1)]; phi=c[0] if 'auth' in P or st(c[0])>st(c[1]) else c[1]
print('centric phases off their allowed values by at most %.3f'%np.abs(np.sin(phi[P['cen'][o]])).max())
eps=np.zeros(len(H))
for R,t in ops: eps+=(H@R==H).all(1)
nsym=len(ops); inv=sum(((H@R)==-H).all(1) for R,t in ops)>0; mu=nsym/eps/np.where(inv,2,1); sh=[np.cos(2*np.pi*(H@np.array(v)/2)).round() for v in ([(0,0,0),(1,1,0),(0,0,1),(1,1,1)] if sg=='P43212' else np.ndindex(2,2,2))]
Fo=P['F'][o]; n=np.sqrt((mu*Fo**2).sum()*(mu*abs(F)**2).sum()); cct=lambda p:max((mu*Fo*abs(F)*(p*np.exp(-1j*phi)).real*s).sum() for s in sh)/n
E=Eng(P,o); h=cal(E); lo=h(.95); q=E.quench(E.run(np.repeat(np.exp(1j*phi)[:,None],32,1),np.linspace(h(.85),lo,300),1),lo,2); e1=energies(E,q)
def job(s): return energies(E,E.quench(E.run(E.rand(s),np.linspace(h(.4),lo,1500),s),lo,s+1))
with get_context('fork').Pool(4) as p: r=np.concatenate(p.map(job,[900+10*i for i in range(8)]))
W=P['W']; pos=np.full(P['nu'],-1); pos[o]=np.arange(len(o)); t=pos[P['tri']]; m=(t>=0).all(1); w=W[m]; z=(w*np.exp(1j*(P['sgn'][m]*phi[t[m]]).sum(1))).sum()/np.sqrt((abs(w)**2).sum()/2)
print('SIGNAL',' '.join(sys.argv[4:]) or fn.split('/')[-1],'n',len(o),'links inside',m.sum(),'| strength %.1f (sine part %.1f)'%(z.real,z.imag),'| amplitude agreement %.2f'%np.corrcoef(Fo,abs(F))[0,1],'| right settled median %.0f best %.0f cc %.2f | random median %.0f sd %.1f best of 256 %.0f | LEAD %.1f'%(np.median(e1),e1.max(),np.median([cct(q[:,i]) for i in range(32)]),np.median(r),r.std(),r.max(),(np.median(e1)-np.median(r))/r.std()),flush=True)

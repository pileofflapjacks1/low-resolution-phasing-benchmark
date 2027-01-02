"""ls1.py a.pkl weights pdb indexing hand answer.npz : AFTER the test. Least-squares fit of the observed deviations for the right phases, the search's answer and other settled starts, on the same reflections. Fit = correlation of predicted and observed deviations, in spreads; overall scale free"""
import sys; apk,wfn,pdbf,ixs,hand,ansf=sys.argv[1:7]; sys.argv=['lk',wfn,pdbf,ixs]; exec(open('/home/user/gr/code/lk.py').read().split('def S(m,n)')[0].replace("'/home/user/gr/w/'+",''))
import sspence.response as R
a=pickle.load(open(apk,'rb')); assert (a['hkl']==P['Hu']).all(); g,wt,mu=R.derivatives(a); d=np.load(ansf); o=d['o']; m=np.zeros(P['nu'],bool); m[o]=True; u=a['e_u']; k=m[u].all(1)&(u[:,0]!=u[:,1])&(u[:,1]!=u[:,2])&(u[:,0]!=u[:,2]); u=u[k]; s_=a['e_s'][k]; ec=a['e_const'][k]; C=a['C'][k]; r=a['e_row'][k]; n=len(a['y']); orb=a['orb']; b=a['base']*a['scale']
fm=R.weights(a)[2]; am=fm*a['scale']; e=a['y']-mu; nf=len(a['fe'])
def pred(ph):
    q=np.bincount(r,(C*np.exp(1j*((ph[u]*s_).sum(1)+ec))).real,n)*am; return q-mu*(np.bincount(orb,wt*mu*q,nf)/np.maximum(np.bincount(orb,wt*mu*mu,nf),1e-30))[orb]
def rep(name,ph):
    q=pred(ph); L=(wt*e*q).sum(); V=(wt*q*q).sum(); print('%-22s linear %.0f  size of prediction %.0f  fit in spreads %.1f  best scale %.2f  misfit gain %.0f'%(name,L,V,L/np.sqrt(V),L/V,L*L/V/2),flush=True)
full=lambda z:(lambda q:(q.__setitem__(o,np.angle(z)),q)[1])(np.zeros(nf)); h=-1 if hand=='1' else 1
rep('right phases',h*p); Z=d['Z']; rep('winner',full(Z[:,0]))
for i in (8,20,40,63): rep('other start %d'%i,full(Z[:,i]))
rep('all equal',np.zeros(nf)); rng=np.random.default_rng(0)
x=rng.uniform(-np.pi,np.pi,nf); x[P['cen']]=np.pi*rng.integers(0,2,P['cen'].sum()); rep('random phases',x)

import sys,time,pickle,numpy as np
from pipe import *
D=pickle.load(open('/home/user/ed/sim/sim.pkl','rb')); noise=float(sys.argv[1]); nc=int(sys.argv[2]); nref=int(sys.argv[3]); starts=int(sys.argv[4]); shuf=int(sys.argv[5]) if len(sys.argv)>5 else None
r=np.random.default_rng(5); C=[]
for c in D['crystals'][:nc]:
    o=c['obs']; I=o[:,4]; bg=np.median(I)*.1; s=np.sqrt((noise*I)**2+bg**2); C.append(dict(U0=c['U0'],axis=np.array([1.,0,0]),k0=np.array([0,0,1.]),obs=np.c_[o[:,:4],r.normal(I,s),s]))
t=time.time(); P=prepare(C,D['cell'],2.0,dict(C=404,N=110,O=128,S=12),shuffle=shuf); print('true T',np.sort([c['T'] for c in D['crystals'][:nc]]).astype(int),'prep',round(time.time()-t))
pickle.dump(P,open('/home/user/ed/sim/P_%s_%d_%s.pkl'%(noise,nc,shuf),'wb')); N=np.abs(D['H']).max(0); tab=np.zeros(2*N+1,complex); tab[tuple((D['H']+N).T)]=D['F']; Ft=tab[tuple((P['Hu']+N).T)]
g=P['good']; print('amp corr',np.corrcoef(P['F'][g],abs(Ft)[g])[0,1],'scale',P['F'][g].sum()/abs(Ft)[g].sum())
pt=np.angle(Ft); t3=P['tri']; th=(P['sgn']*pt[t3]).sum(1); W=P['W']; Qt=(W*np.exp(1j*th)).real.sum(); Qi=(W*np.exp(-1j*th)).real.sum()
print('Q true',Qt,'inverse',Qi,'max possible',abs(W).sum(),'z',Qt/np.sqrt((abs(W)**2).sum()/2),'triplets',len(W))
t=time.time(); order,R=search(P,nref,starts,1); 
sel=order; print('Qtrue(sel)',score(P,pt,sel),'time',round(time.time()-t))
for q,phi in R[:3]+R[-1:]:
    X=P['F'][sel]*np.exp(1j*phi[sel]); c,s=cc(P['Hu'][sel],X,Ft[sel]); ci,_=cc(P['Hu'][sel],X,Ft[sel].conj()); print(round(q,1),'cc',round(c,3),'inv',round(ci,3))

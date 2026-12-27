import sys; sys.path[:0]=['/home/user/pk/code','/home/user/ed/code']; import pickle,numpy as np,time
from pipe4 import prepare; from assemble import load,tocr,CELL
A=pickle.load(open('/home/user/ed/out/A_ob.pkl','rb')); X=[x for x in load('/tmp/m.pkl',2.0,verbose=False) if x['run'] in A['runs']]; t=time.time()
P=prepare(tocr(X),CELL,'P21',2.0,dict(C=404,N=110,O=128,S=12),Bfix=4.,verbose=False); print('time',time.time()-t,P['nu'],A['nu'],len(P['W']),len(A['W']))
f=lambda Q:{tuple(map(int,x)):v for x,v in zip(np.c_[Q['Hu'][Q['tri']].reshape(-1,9),Q['sgn']],Q['W'])}
a=f(A);b=f(P);k=list(a.keys()&b.keys()); x=np.array([a[i] for i in k]);y=np.array([b[i] for i in k]); print('common',len(k),'real cc',(x*y.conj()).real.sum()/np.sqrt((abs(x)**2).sum()*(abs(y)**2).sum()))

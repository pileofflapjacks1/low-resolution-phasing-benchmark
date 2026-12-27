"""structure-free: do two weight sets agree in hand? correlation of W between sets, straight and conjugated"""
import sys,pickle,numpy as np
def key(P):
    T=P['Hu'][P['tri']]*P['sgn'][...,None]; return P['tri'],P['sgn'],P['W'],T
a,b=[pickle.load(open(f,'rb')) for f in sys.argv[1:3]]; da={}
for t,s,w in zip(a['tri'],a['sgn'],a['W']):
    k=tuple(sorted((tuple(a['Hu'][i]),int(q)) for i,q in zip(t,s))); da[k]=w
x=[];y=[]
for t,s,w in zip(b['tri'],b['sgn'],b['W']):
    k=[(tuple(b['Hu'][i]),int(q)) for i,q in zip(t,s)]; k1=tuple(sorted(k)); k2=tuple(sorted((h,-q) for h,q in k))
    if k1 in da: x.append(da[k1]);y.append(w)
    elif k2 in da: x.append(np.conj(da[k2]));y.append(w)
x=np.array(x);y=np.array(y); n=np.sqrt((abs(x)**2).sum()*(abs(y)**2).sum()/2); print(sys.argv[1:],'common',len(x),'same hand z %.1f'%((x.conj()*y).real.sum()/np.sqrt((abs(x)**2*abs(y)**2).sum()/2)),'opposite hand z %.1f'%((x*y).real.sum()/np.sqrt((abs(x)**2*abs(y)**2).sum()/2)))

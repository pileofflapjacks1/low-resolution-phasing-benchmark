"""diagnostic (uses known phases): information in the terms against the number of phases, for growing reflection sets"""
import sys; sys.path.insert(0,'/home/user/ed/code'); from joint import *
from sspence.response import convert
T=pickle.load(open('/home/user/ed/out/tab_%s.pkl'%sys.argv[1],'rb')); d,t=convert([T]); P=topack(d,t); F=np.angle(fc('/home/user/ed/ref/pdb9pis.ent',P['Hu'])); O=d['order']; print(len(O),'refl',len(P['tri']),'terms, max |W|',abs(P['W']).max())
import fast
for n in map(int,sys.argv[2:]):
    o=O[:n]; arr=compactn(P,o); m=np.isin(P['tri'],o).all(1); W=P['W'][m]; sd=np.sqrt((abs(W)**2).sum()/2); q=score(P,F,o)
    ptr=arr[0]; loc=np.median([abs(arr[-1][ptr[i]:ptr[i+1]]).max(initial=0) for i in range(len(o)//4)])
    z=fast.heat(len(o),P['cen'][o],*arr,loc*np.r_[np.full(60,.3),np.linspace(.3,.02,60)],np.exp(1j*F[o]),1); f=np.zeros(P['nu']); f[o]=np.angle(z); ql=score(P,f,o)
    R=run(P,o,8,800,5); print(n,'terms',m.sum(),'sd %.0f true %.0f (%.1f sd) true relaxed %.0f (cc %.2f) best of 8 random %.0f cc %.2f'%(sd,q,q/sd,ql,truecc(P,f,o),R[0][0],truecc(P,R[0][1],o)),flush=True)

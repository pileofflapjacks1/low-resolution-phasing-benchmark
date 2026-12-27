import sys,time,pickle,numpy as np; from pipe import *
P=pickle.load(open(sys.argv[1],'rb')); D=pickle.load(open('/home/user/ed/sim/sim.pkl','rb'))
N=np.abs(D['H']).max(0); tab=np.zeros(2*N+1,complex); tab[tuple((D['H']+N).T)]=D['F']; Ft=tab[tuple((P['Hu']+N).T)]; pt=np.angle(Ft)
import pipe
order=ordering(P,1024); ptr,tri,sg=adjacency(P); W=P['W']
for n in (128,256,512,1024): print(n,'Qtrue',round(score(P,pt,order[:n])))
from multiprocessing import get_context
def job(a):
    st,sw,T,seed=a; phi=anneal(P['nu'],P['cen'],np.zeros(P['nu']),ptr,tri,sg,W,order,np.array(st),sw,seed,T); return score(P,phi,order[:st[-1]]),phi
loc=np.median([np.abs(W[tri[ptr[i]:ptr[i+1],0]]).max(initial=0) for i in order[:256]]); print('loc',loc)
with get_context('fork').Pool(4) as p:
    for st,sw,f in [((1024,),400,1),((1024,),400,3),((1024,),400,.3),((256,512,1024),400,1),((1024,),1500,1)]:
        t=time.time(); R=p.map(job,[(st,sw,f*loc,s) for s in range(8)]); R.sort(key=lambda r:-r[0]); s=order; out=[]
        for q,phi in R[:3]: out.append((round(q),round(cc(P['Hu'][s],P['F'][s]*np.exp(1j*phi[s]),Ft[s])[0],2)))
        print(st,sw,f,out,round(time.time()-t),flush=True)

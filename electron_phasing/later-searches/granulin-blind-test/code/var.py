"""var.py a.pkl pdb SG indexing taus.. : strength of right phases against the tau of the crystal-by-reflection term (simulated or already opened proteins only)"""
import sys; sys.path[:0]=['/home/user/cg','/home/user/ed/code','/home/user/sp','/home/user/pk/code']; import pickle,numpy as np,gemmi,truth as T; from dyn import bmat,fe; import sspence.response as R
from joint import topack; from beam5 import ordering
a=pickle.load(open(sys.argv[1],'rb')) if isinstance(sys.argv[1],str) else 0; pdb,sg,ix=sys.argv[2],sys.argv[3],int(sys.argv[4]); src=open(R.__file__).read()
H=a['hkl']; M=np.array([[0,1,0],[1,0,0],[0,0,-1]]); H=H@M.T if ix else H; ops=[(np.array(q.rot)/24.,np.array(q.tran)/24.) for q in gemmi.SpaceGroup(sg).operations()]; cell,_,x,e,oc,b=T.model(pdb); B,V=bmat(cell); f=x@B; s2=(np.linalg.norm(H@B.T,axis=1)/2)**2; F=np.zeros(len(H),complex); ff={k:fe(k,s2) for k in set(e)}
for i in range(0,len(f),200):
    A=np.array([ff[k] for k in e[i:i+200]]).T*oc[i:i+200]*np.exp(-np.outer(s2,b[i:i+200]))
    for Q,t in ops: F+=(A*np.exp(-2j*np.pi*(H@(f[i:i+200]@Q.T+t).T))).sum(1)
p=np.angle(F)
print('amplitude agreement %.2f'%np.corrcoef(abs(F),a['fe'])[0,1],'rows',len(a['y']),'families',len(H),'obs per family and crystal %.1f'%(len(a['y'])/len(np.unique(a['orb']*1000+a['crystal']))))
for tau in sys.argv[5:]:
    exec(compile(src.replace('tau = 0.24','tau = %s'%tau),'r','exec'),R.__dict__); d,t=R.convert([a],cell=a['cell']); P=topack(d,t); W=P['W']; v=W*np.exp(1j*(P['sgn']*p[P['tri']]).sum(1)); n=lambda m:'%.1f (sine %.1f)'%(v[m].real.sum()/np.sqrt((abs(W[m])**2).sum()/2),v[m].imag.sum()/np.sqrt((abs(W[m])**2).sum()/2)); out=['all '+n(abs(W)>0)]
    for N in (1024,2048):
        o=ordering(P,N); m=np.zeros(P['nu'],bool); m[o]=True; m=m[P['tri']].all(1); out.append('%d: %s'%(N,n(m)))
    print('tau',tau,'strength',' | '.join(out),flush=True)

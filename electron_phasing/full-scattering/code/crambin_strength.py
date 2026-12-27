import sys,glob,pickle,os,numpy as np; sys.path[:0]=['/home/user/mod','/home/user/ed/code']; os.chdir('/home/user/mod')
from t2 import *
for f in sorted(glob.glob('/home/user/ed/out/*_ob.pkl')):
    try:
        P=pickle.load(open(f,'rb')); o=ordering(P,1024); J=Judge(P,o); phi=np.zeros(P['nu']); phi[o]=np.angle(J.T); m0=np.zeros(P['nu'],bool); m0[o]=abs(J.T)>0; m=m0[P['tri']].all(1); W=P['W'][m]; t=np.exp(1j*(P['sgn'][m]*phi[P['tri'][m]]).sum(1)); s=np.sqrt((abs(W)**2).sum()/2); print(os.path.basename(f),'z %.1f'%((W*t).real.sum()/s),'conj %.1f'%((W*t.conj()).real.sum()/s),m.sum(),flush=True)
    except Exception as e: print(f,repr(e)[:150])

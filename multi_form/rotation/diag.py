import os,sys; sys.path.insert(0,os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from paths import *
import sys; pass; from tol2 import *
z_=np.load(sys.argv[1]); idx={'4lzt':0,'193l':1,'8dz7':2,'1aki':3,'2fbb':4,'1ps5':5}; U=FULL[5]['R']; P=[]
for p,F in zip(forms,FULL):
    st=gemmi.read_structure(D+p+'.cif'); A=np.array(st.cell.orth.mat);B=np.array(st.cell.frac.mat)
    c=[A@r@B@z_['q%d'%idx[p]]@U for r,_ in F['ops']]; c=min(c,key=lambda r:np.trace(np.eye(3)-r@F['R'].T)); P.append((c,F['t']))
print('start',perr(P)); rng=np.random.default_rng(7)
for d in ([3.] if sys.argv[2]=='3' else [8,6,5,4]):
    setres(d); G=outline('realistic')
    for r in range(1 if d<=4 else 3):
        Q,C=setup(G,P); y,c,R,r0=solve(Q,rng,16,300); j=np.argmin(R); print(sys.argv[2],d,'misfit %.3f phase err %.0f random %.0f pos %s'%(R[j],score(y[:,j])[0],score(r0)[0],perr(P)),flush=True)
        if d>4: P=refine(G,C@c[:,j],P,6)

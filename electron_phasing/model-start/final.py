"""frozen test on set 2; usage final.py half model | half omit"""
from omit import *
half,what=sys.argv[1:3]; P=pickle.load(open('/home/user/ed/out/%s_ob.pkl'%half,'rb')); o=ordering(P,1024); fn='m_%s.pdb'%('1okh' if what=='omit' else what); x,e,b,r=read(fn); mod=(x,e,b,r)
L=place(P,mod,nrot=5000,ntop=60,seed=1); E=Eng(P,o); q=[E.q(fom(prior(P,phases(P,mod,*l[1:]))[0][o],P['cen'][o])[:,None])[0] for l in L[:30]]
z0=phases(P,mod,*L[0][1:])[o]; H=P['Hu'][o]; same=[cc(H,phases(P,mod,*l[1:])[o],z0)[0]>.8 for l in L[:30]]; print(half,what,'fit %.3f, best different %.3f; Q of chosen %.0f, best Q among different placements %.0f'%(L[0][0],max(l[0] for l,s in zip(L,same) if not s),q[0],max(v for v,s in zip(q,same) if not s)),flush=True)
if what!='omit': fulltest(P,o,mod,L,1,46)
else:
    for lo,hi in ((1,15),(16,30),(31,46)): k=(r<lo)|(r>hi); print('  left out',lo,hi,(~k).sum(),'of',len(k),'atoms'); fulltest(P,o,(x[k],e[k],b[k],r[k]),L,lo,hi)

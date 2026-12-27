import sys; sys.path.insert(0,'/home/user/ed/code'); from qt2 import *; from sspence.run import subset
for h in 'AB': T[h]['names']=np.array([h+str(n) for n in T[h]['names']])
def go(tabs,perm=None,lab=''):
    d,t=convert(tabs,perm,cell=T['A']['cell']); F=np.angle(fc('/home/user/ed/ref/pdb9pis.ent',d['hkl'].astype(int)))
    for n in (512,768,1024,1536,None):
        a,u=subset(dict(d,phi=F),t,n); F2=F[d['order'][:n]] if n else F; s=np.sqrt((abs(u['c'])**2).sum()/2); q=score(u,F2); print(lab,n,'terms',len(u['c']),'Qtrue %.0f z %.1f noise-sd %.0f per-phase %.2f'%(q,q/s,s,q/s/np.sqrt(len(F2))),flush=True)
    return d,t
go([T['A']],None,'A'); d,t=go([T['A'],T['B']],None,'A+B'); pickle.dump((d,t),open('/home/user/ed/out/AB_auth.pkl','wb')); p=[shuffle(T[h],170001818+i,1) for i,h in enumerate('AB')]; pickle.dump(convert([T['A'],T['B']],p,cell=T['A']['cell']),open('/home/user/ed/out/ABs_auth.pkl','wb'))
# mine
from pipe import score as sc, ordering
for h in 'AB':
    P=pickle.load(open('/home/user/ed/out/%s.pkl'%h,'rb')); F=np.angle(fc('/home/user/ed/ref/pdb9pis.ent',P['Hu'])); W=P['W']; o=ordering(P,1024)
    print('mine',h,'Qtrue %.0f z %.1f mirror %.0f'%(sc(P,F,np.arange(P['nu'])),sc(P,F,np.arange(P['nu']))/np.sqrt((abs(W)**2).sum()/2),sc(P,-F,np.arange(P['nu']))),'1024:',round(sc(P,F,o)))

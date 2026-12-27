import sys,pickle; sys.path[:0]=['/home/user/ed/authors/SSpence-main','/home/user/ed/code']
import numpy as np; from sspence.response import convert,shuffle; from truth import fc; from sspence.anneal import score
T={h:pickle.load(open('/home/user/ed/out/tab_%s.pkl'%h,'rb')) for h in 'AB'}
def qt(tabs,perm=None,lab=''):
    d,t=convert(tabs,perm); s=np.sqrt((abs(t['c'])**2).sum()/2); o=[]
    for e in('pdb9pis.ent','pdb1ejg.ent'):
        F=fc('/home/user/ed/ref/'+e,d['hkl'].astype(int))
        # origin of the deposited model may differ; triplet sums do not depend on it
        q,m=score(t,np.angle(F)),score(t,-np.angle(F)); o.append('%s Q=%.0f z=%.1f mirror Q=%.0f z=%.1f'%(e[3:7],q,q/s,m,m/s))
    print(lab,o,'sum|W| %.0f'%abs(t['c']).sum(),flush=True); return d,t
if __name__=='__main__':
    for h in 'AB': qt([T[h]],None,h); qt([T[h]],[shuffle(T[h],170001818,1)],h+' scrambled')
    qt([T['A'],T['B']],None,'A+B')

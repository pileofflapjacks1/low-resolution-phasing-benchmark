"""How many crystals are needed? Random subsets of the 40; excluded crystals get no weight. Structure used only to label solved / not solved."""
import sys; sys.path.insert(0,'/home/user/ed/code'); from joint import *; from sspence.response import convert
T={h:pickle.load(open('/home/user/ed/out/tab_%s.pkl'%h,'rb')) for h in 'AB'}
for h in 'AB': T[h]['names']=np.array([h+str(n) for n in T[h]['names']])
for N in map(int,sys.argv[3:]):
    for rep in range(int(sys.argv[2])):
        r=np.random.default_rng(100*N+rep); tb=[]
        for h in 'AB': a=dict(T[h]); k=r.permutation(20)[:N//2]; a['free']=a['free']|~np.isin(a['scan'],k); tb.append(a)
        d,t=convert(tb,None,cell=T['A']['cell']); P=topack(d,t); o=d['order'][:1024]; o=o[np.isin(o,P['tri'][abs(P['W'])>0])]; R=run(P,o,int(sys.argv[1]),1500,rep*100); F=np.angle(fc('/home/user/ed/ref/pdb9pis.ent',P['Hu'])); c=[truecc(P,x[1],o) for x in R[:6]]; print(N,'crystals, subset',rep,'top scores',[round(x[0]) for x in R[:3]],'median',round(np.median([x[0] for x in R])),'vs structure',c,'true-phase score',round(score(P,F,o)),flush=True)

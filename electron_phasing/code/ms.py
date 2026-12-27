import sys; sys.path.insert(0,'/home/user/ed/code'); from joint import *
n,starts,sw=map(int,sys.argv[1:4])
for f in ('mine40','mine40s'):
    P=pickle.load(open('/home/user/ed/out/%s.pkl'%f,'rb')); o=ordering(P,n); R=run(P,o,starts,sw,1); F=np.angle(fc('/home/user/ed/ref/pdb9pis.ent',P['Hu'])); print(f,n,[round(r[0]) for r in R[:6]],'median',round(np.median([r[0] for r in R])),'vs structure',truecc(P,R[0][1],o),'mirror',truecc(P,R[0][1],o,True),'2nd',truecc(P,R[1][1],o),'| true-phase score',round(score(P,F,o)),flush=True); pickle.dump((o,R[:10]),open('/home/user/ed/out/%s_%d_sol.pkl'%(f,n),'wb'))

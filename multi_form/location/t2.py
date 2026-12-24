from core import *
N='4lzt,7p6m,1ps5,2pc2,2d4j,193l,8dz7,1aki,2fbb'.split(','); S=Set(N,'193l','rot_lyso9.npz',sys.argv[1]); rng=np.random.default_rng(0); tt=[S.truet(i) for i in range(S.n)]
print('free axes',[f['ax'] for f in S.F],'origins',[len(f['org']) for f in S.F],'corr(b,model)',[round(float(np.corrcoef(f['b'],abs(f['own'])*f['W'])[0,1]),2) for f in S.F])
wO=Rot.from_rotvec([1.2,.5,-.8]).as_matrix()@S.trueO
for d in (6,5,4):
    for nm,X,O in (('outline',outline(S.xyz,22100,20,d/2),S.trueO),('tight',outline(S.xyz,18000,20,d/2),S.trueO),('misfaced',outline(S.xyz,22100,20,d/2),wO),('ball20',ball(20,d/2),None)):
        if d==4 and nm!='outline' : continue
        r=Res(S,d,X,O)
        for use in ([0,1,2,4],[0,1,2,3],[0,1,2,3,4],[0,1,2,3,4,5]):
            t0=time.time(); R,rho,u=r.solve(tt,use,rng); j=np.argmin(R); e,_=r.err(u[:,j],use); wr=[]
            one=[]
            for _ in range(3):
                tw=[t+rng.uniform(-20,20,3) for t in tt]; wr.append(r.solve(tw,use,rng)[0].min()); tw=list(tt); k=use[2+_%(len(use)-2)]; tw[k]=tt[k]+rng.uniform(-20,20,3); one.append(r.solve(tw,use,rng)[0].min())
            out=''
            for i in [i for i in range(S.n) if i not in use][:3]:
                c=np.concatenate([tt[i][None],tt[i]+rng.uniform(-25,25,(1500,3))]); v=r.tf(i,rho[:,j],c); out+=' %s %.2f/%.2f #%d;'%(N[i],v[0],v[1:].max(),(v[1:]>v[0]).sum())
            print('%g A %-8s %s dat/par %.1f | right %.3f err %.0f | all wrong %.3f (sd %.3f) one wrong %s |%s %.1fs'%(d,nm,use,sum(len(r.b[i]) for i in use)/r.rank,R[j],e,np.mean(wr),np.std(wr),np.round(one,3),out,(time.time()-t0)/7),flush=True)

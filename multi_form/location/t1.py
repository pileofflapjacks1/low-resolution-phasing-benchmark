from loc import *
src='S3'; amp=amplitudes(src); rng=np.random.default_rng(0)
print('data-only scale vs model-based amplitudes, R per form',[round(float(abs(amp[FORM==i]*np.dot(amp[FORM==i],abs(z0['S3'][FORM==i]))/np.dot(amp[FORM==i],amp[FORM==i])-abs(z0['S3'][FORM==i])).sum()/abs(z0['S3'][FORM==i]).sum()),3) for i in range(6)])
O=trueO(); tt=[best_equiv(i) for i in range(6)]
wrongO=Rot.from_rotvec([1.2,.5,-.8]).as_matrix()@O
def ball(r): m=np.arange(-16,17)*2.; X=np.stack(np.meshgrid(m,m,m,indexing='ij'),-1).reshape(-1,3); return X[(X**2).sum(1)<=r*r]
import itertools
for d in (8,6,5):
    sp=d/2.; 
    for nm,X,Oo in (('outline',shape(22100),O),('misfaced',shape(22100),wrongO),('ball20',ball(20),O),('ball23',ball(23),O)):
        # thin grid
        g=np.unique(np.rint(X/sp),axis=0)*sp if True else X
        set_rot(Oo); 
        S=Res(d,amp,g)
        for use in ([0,1,2,3,4,5],[5,4,0],[5,4,0,3],[5,4,1,2]):
            t0=time.time(); R,rho,u,idx=S.solve(tt,use,rng); j=np.argmin(R); e=S.total(u[:,j],idx,use)
            wr=[]
            for _ in range(4):
                tw=[t if i==5 else t+rng.uniform(-20,20,3) for i,t in enumerate(tt)]; wr.append(S.solve(tw,use,rng)[0].min())
            # translation function for a left-out form
            out=''
            if len(use)<6:
                for i in [i for i in range(6) if i not in use][:2]:
                    c=np.concatenate([tt[i][None],tt[i]+rng.uniform(-25,25,(1500,3))]); v=max((S.tf(i,rho[:,j],c) for _ in [0]),key=lambda q:q[0]); out+=' TF %s true %.2f best other %.2f rank %d;'%(forms[i],v[0],v[1:].max(),(v[1:]>v[0]).sum())
            print('%g A %-8s forms %s n %d pts %d | right centres misfit %.3f err %.0f | wrong centres %.3f (sd %.3f) | %s %.1fs'%(d,nm,use,len(idx),len(g),R[j],e,np.mean(wr),np.std(wr),out,(time.time()-t0)/5),flush=True)

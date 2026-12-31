import pickle,numpy as np,sys; sys.path[:0]=['/home/user/ed/code','/home/user/feas']; from feas import ops,sym
def f(fn,keep):
    X=[x for x in pickle.load(open(fn,'rb')) if keep is None or x['run'] in keep]; K=[];J=[];W=[];Q=[]
    b0=np.linspace(.05,1/3+1e-6,9)
    ref={}
    for x in X:
        k=sym(x['h'],ops('P43212'))[1]; b=np.digitize(x['q'],b0); D=abs(x['D']); y=x['I']*D; v=x['V']*D**2; s=np.ones(len(y))
        for i in np.unique(b): s[b==i]=max(y[b==i].mean(),1e-9)
        ok=(x['q']<1/3)&(x['q']>.05); K+=list(k[ok]);J+=list((y/s)[ok]);W+=list((s*s/v)[ok]);Q+=list(x['q'][ok])
    K=np.array(K);J=np.array(J);W=np.array(W);Q=np.array(Q); u,i=np.unique(K,return_inverse=True); q=np.bincount(i,Q)/np.bincount(i)
    r=np.random.default_rng(1).random(len(K))<.5; m=lambda s:np.bincount(i[s],J[s],len(u))/np.maximum(np.bincount(i[s],minlength=len(u)),1)
    a,c=m(r),m(~r); n=np.bincount(i,minlength=len(u)); I=np.bincount(i,W*J)/np.bincount(i,W)*np.sqrt(np.bincount(i,W)); g=np.digitize(q,b0)
    print(fn,len(X),'sweeps, families',len(u),'mult %.0f'%n.mean()); 
    for j in range(1,9): z=(g==j)&(n>3); print('  %.1f A  n %d  I/sigma merged %.1f  half cc %.2f  obs I/s %.2f'%(1/b0[j],z.sum(),I[z].mean(),np.corrcoef(a[z],c[z])[0,1],np.mean((J*np.sqrt(W))[np.digitize(Q,b0)==j])))
f('L.pkl',open('sel.txt').read().strip().split(',')); f('/home/user/pk/'+sys.argv[1],None)

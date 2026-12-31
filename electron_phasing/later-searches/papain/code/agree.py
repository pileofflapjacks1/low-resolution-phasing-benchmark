import sys,pickle,numpy as np; sys.path[:0]=['/home/user/ed/code','/home/user/feas']; from feas import ops,sym
X=pickle.load(open(sys.argv[1],'rb')); T=[]
for x in X:
    m3=x['q']<1/3.; x={k:(v[m3] if hasattr(v,'shape') and v.shape[:1]==m3.shape else v) for k,v in x.items()}
    k=sym(x['h'],ops('P212121'))[1]; J=x['I']*abs(x['D']); b=np.digitize(x['q'],[.1,.15,.2,.25,.3]); e=np.zeros(len(J))
    for i in np.unique(b): e[b==i]=J[b==i]/J[b==i].mean()
    e=np.sqrt(np.clip(e,0,None)); u,i=np.unique(k,return_inverse=True); T.append(dict(zip(u,np.bincount(i,e)/np.bincount(i))))
    # internal agreement: random halves of symmetry mates
    r=np.random.default_rng(0).random(len(k))<.5; a=np.bincount(i[r],e[r],len(u))/np.maximum(np.bincount(i[r],minlength=len(u)),1);c=np.bincount(i[~r],e[~r],len(u))/np.maximum(np.bincount(i[~r],minlength=len(u)),1); m=(np.bincount(i[r],minlength=len(u))>0)&(np.bincount(i[~r],minlength=len(u))>0); print(x['run'],'unique',len(u),'within-crystal cc %.2f'%np.corrcoef(a[m],c[m])[0,1])
for i in range(len(X)): print(X[i]['run'],[round(float(np.corrcoef(*np.array([[T[i][k],T[j][k]] for k in T[i].keys()&T[j].keys()]).T)[0,1]),2) for j in range(len(X))])

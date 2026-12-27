import pickle,numpy as np,sys,itertools; sys.path[:0]=['/home/user/ed/code','/home/user/feas']; from feas import ops,sym
X=pickle.load(open('L.pkl','rb')); O=ops('P43212'); b0=[.1,.15,.2,.25,.3,.34]
def nrm(q,y):
    b=np.digitize(q,b0); s=np.ones(len(y))
    for i in np.unique(b): s[b==i]=max(y[b==i].mean(),1e-9)
    return np.sqrt(np.clip(y/s,0,None))
T=[]
for x in X:
    k=sym(x['h'],O)[1]; m=x['q']<.34; T.append((k[m],nrm(x['q'],x['I']*abs(x['D']))[m]))
def merge(j):
    K=np.concatenate([T[i][0] for i in range(len(X)) if i!=j]);Y=np.concatenate([T[i][1] for i in range(len(X)) if i!=j]); u,i=np.unique(K,return_inverse=True); return u,np.bincount(i,Y)/np.bincount(i)
for j,x in enumerate(X):
    u,Y=merge(j); m=x['q']<.34; h=x['h'][m]; y=T[j][1]; r=[]
    for o in itertools.product((-1,0,1),repeat=3):
        k=sym(h+np.array(o),O)[1]; p=np.clip(np.searchsorted(u,k),0,len(u)-1); g=u[p]==k; r.append((np.corrcoef(y[g],Y[p[g]])[0,1] if g.sum()>50 else 0,o))
    c0=[a for a,o in r if o==(0,0,0)][0]; r.sort(reverse=True); k=T[j][0]; p=np.clip(np.searchsorted(u,k),0,len(u)-1); g=u[p]==k; f=x['frame'][m]; e=np.linspace(f.min(),f.max()+1,7); fr=[round(float(np.corrcoef(y[g&(f>=a)&(f<b)],Y[p[g&(f>=a)&(f<b)]])[0,1]),2) if (g&(f>=a)&(f<b)).sum()>20 else None for a,b in zip(e,e[1:])]
    I=[round(float(x['I'][m][(f>=a)&(f<b)].mean()),1) for a,b in zip(e,e[1:])]
    print(x['run'],'cc %.2f best offset %s %.2f'%(c0,r[0][1],r[0][0]),'by angle',fr,'mean I',I,'max I %.0f'%x['I'].max())

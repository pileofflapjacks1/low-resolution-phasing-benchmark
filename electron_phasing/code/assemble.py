"""Exported DIALS results -> crystals for pipe.prepare. Uses only intensities, geometry and the known cell / P21.
Resolves (h,k,l)/(h,-k,-l) by mutual intensity correlation."""
import pickle,numpy as np,sys
sys.path.insert(0,'/home/user/ed/code')
CELL=(40.96,18.65,22.52,90,90.77,90); GAIN=55.; F2=np.array([1,-1,-1])
def load(fn,dmin=1.8,verbose=True):
    from phase import sym_p21
    from dyn import bmat
    D=pickle.load(open(fn,'rb'))
    for c in D: c['A']=c['A'].reshape(-1,3,3)
    B,_=bmat(CELL); X=[]
    for c in D:
        ok=(c['part']>.9)&(c['V']>0)&(c['frame']>1.5)&(c['frame']<293.5); h=c['h'][ok]; I=c['I'][ok];V=c['V'][ok]*GAIN; phi=c['phi'][ok]
        pr=c['prf'][ok]&(c['Vp'][ok]>0); 
        q=np.linalg.norm(h@B.T,axis=1); m=(q<1/dmin); fr=np.clip(c['frame'][ok],0,len(c['A'])-1).astype(int)
        A=c['A'][fr] if len(c['A'])>2 else np.repeat(c['A'][:1],len(h),0)
        X.append(dict(run=c['run'],mos=min(.4,max(.03,c['sig_m'])),h=h[m],I=I[m],V=V[m],phi=phi[m],A=A[m],axis=c['axis'],k0=c['s0'],q=q[m]))
    # normalised log-ish intensities, Lorentz corrected roughly
    def table(x,flip):
        h=x['h']*F2 if flip else x['h']; q=np.einsum('nij,nj->ni',x['A'],x['h']); ax=x['axis']; k0=x['k0']; 
        from dyn import rotv
        L=np.array([abs(np.dot(np.cross(ax,rotv(ax,p)@v),k0)) for p,v in zip(x['phi'],q)]); J=x['I']*L; b=np.digitize(x['q'],np.linspace(0,.56,9)); e=np.zeros(len(J))
        for k in np.unique(b): g=b==k; e[g]=J[g]/max(J[g].mean(),1e-9)
        z=np.sqrt(np.clip(e,0,None)); hu,key,_,_=sym_p21(h); u,i=np.unique(key,return_inverse=True); return dict(zip(u,np.bincount(i,z)/np.bincount(i)))
    T=[[table(x,f) for f in (0,1)] for x in X]; n=len(X); W=np.zeros((n,n)); cc=np.zeros((n,n,2))
    for i in range(n):
        for j in range(i):
            for f in (0,1):
                k=T[i][0].keys()&T[j][f].keys(); 
                if len(k)>25: a=np.array([[T[i][0][q],T[j][f][q]] for q in k]); cc[i,j,f]=cc[j,i,f]=np.corrcoef(a.T)[0,1]*min(1,np.sqrt(len(k)/200))
            W[i,j]=W[j,i]=cc[i,j,0]-cc[i,j,1]
    w,v=np.linalg.eigh(W); s=np.sign(v[:,-1]); s[s==0]=1
    for _ in range(50): 
        t=np.sign(W@s); t[t==0]=1
        if (t==s).all(): break
        s=t
    if verbose: print('ambiguity: aligned margin per crystal'); 
    for i,x in enumerate(X):
        a=np.mean([cc[i,j,0 if s[i]==s[j] else 1] for j in range(n) if j!=i]); b=np.mean([cc[i,j,1 if s[i]==s[j] else 0] for j in range(n) if j!=i]); x['ccin'],x['ccout']=a,b
        if verbose: print(x['run'],len(x['h']),'I/s %.1f'%np.median(x['I']/np.sqrt(x['V'])),'cc right %.2f wrong %.2f'%(a,b),int(s[i]))
        if s[i]<0: x['h']=x['h']*F2; x['A']=x['A']*F2[None,None,:]
    return X
def tocr(X):
    out=[]
    for x in X:
        sc=1e-3; out.append(dict(run=x['run'],mos=x['mos'],axis=x['axis'],k0=x['k0'],Aobs=x['A'],obs=np.c_[x['h'],x['phi'],x['I']*sc,np.sqrt(x['V'])*sc]))
    return out
if __name__=='__main__': X=load(sys.argv[1])

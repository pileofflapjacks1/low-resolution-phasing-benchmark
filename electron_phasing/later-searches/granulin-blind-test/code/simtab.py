"""simtab.py out.pkl ncryst deg nmul seed : fake spot tables; ANOTHER protein (7SKX) in granulin's cell, random choice of the two indexings"""
import sys,os,pickle,numpy as np; out=os.path.abspath(sys.argv[1]); NC,DEG,NM,SEED=int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]),int(sys.argv[5])
sys.argv=['c','gr','1','6','1',str(SEED)]; src=open('/home/user/cand/c.py').read().split('t=time.time(); z=')[0]; exec(src)
z=Crystal(f,sg,3.0,kv); open(out+'.pdb','w').write(open(f).read()); r=np.random.default_rng(seed+50); X=[]
nc,deg,seed=NC,DEG,SEED
for c in range(nc):
    box={}; so=feas.sweep_obs
    def cap(z_,r_,d_,o_): box['Q'],ob,ph=so(z_,r_,d_,o_); box['ob'],box['ph']=ob,ph; return box['Q'],ob,ph
    feas.sweep_obs=cap; simulate.__globals__['sweep_obs']=cap
    pa=feas.paths
    def cp(Q,H,tab,N,ui,u,K,ob,ph,R0,n_): a=pa(Q,H,tab,N,ui,u,K,ob,ph,R0,n_); box['k']=abs(a[4])>.06; return a
    simulate.__globals__['paths']=cp
    rec={}; cc0=feas.coeffs
    def cf(*a): m=cc0(*a); rec['mu']=m.copy(); rec['a']=a; return m
    simulate.__globals__['coeffs']=cf
    simulate(z,1,deg,3.0,.4,seed*100+c); simulate.__globals__['sweep_obs']=so; simulate.__globals__['paths']=pa; simulate.__globals__['coeffs']=cc0
    a=rec['a']; C=a[-1]; pt=a[6]; n=len(rec['mu']); jj=np.repeat(np.arange(n),np.diff(pt)); k=box['k']; ob=box['ob'][k]; ph=box['ph'][k]; Q=box['Q']
    A,Bq,_,_,_=pa(Q,z.H,z.tab,z.N,z.ui,z.u,z.K,ob,ph,None,34); kk=A>=0; aa=A[kk]; qq=Bq[kk]; g=ob[jj]; th=2*np.pi*(z.d[aa]+z.d[qq]-z.d[g])+z.s[aa]*z.phi[z.ui[aa]]+z.s[qq]*z.phi[z.ui[qq]]-z.s[g]*z.phi[z.ui[g]]
    mu=rec['mu']; m_=np.bincount(jj,(C*np.exp(1j*th)).real,n); s=NM*np.sqrt((.15*mu)**2+(.11*mu.mean())**2); I=mu+.4*m_+s*r.normal(size=n)
    H=z.H[ob]; R=np.linalg.lstsq(z.H@z.B.T,Q,rcond=None)[0].T; AM=R@z.B; fl=r.random()<.5
    if fl: M=np.array([[0,1,0],[1,0,0],[0,0,-1]]); H=H@M.T; AM=AM@np.linalg.inv(M)
    sc=1e6/mu.mean(); w0=np.degrees(ph.min())-.5; fr=(np.degrees(ph)-w0)/.5; q=np.linalg.norm(H@z.B.T,axis=1)
    X.append(dict(run='c%02d'%c,h=H.astype(float),I=I*sc,V=(s*sc)**2,bgv=(s*sc)**2,phi=ph,frame=fr,A=np.repeat(AM[None],n,0),axis=np.array([1.,0,0]),s0=np.array([0,0,z.K]),cell=(103.3,)*3+(90.,)*3,q=q,D=np.ones(n),sig_m=.1,flip=fl))
pickle.dump(X,open(out,'wb')); print('crystals',nc,'spots',[len(x['h']) for x in X][:5],'flipped',''.join('01'[x['flip']] for x in X))

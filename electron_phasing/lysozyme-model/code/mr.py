"""mr.py model.pdb out.pdb : rotation + translation search against the measured amplitudes only (P43212); no known structure is read"""
import sys,pickle,numpy as np,numba as nb,time; sys.path[:0]=['/home/user/ed/code','/home/user/feas','/home/user/pk/code']; from feas import ops; from scipy.spatial.transform import Rotation as Ro; from scipy.optimize import minimize; from multiprocessing import Pool
CELL=np.array([78.5,78.5,37.0]); OP=ops('P43212'); P=pickle.load(open('/home/user/ly/w4.pkl','rb')); q=np.linalg.norm(P['Hu']@P['B'].T,axis=1); W=dict(C=2.5,N=2.2,O=2.,S=5.2)
def read(fn): L=[l for l in open(fn) if l.startswith('ATOM') and l[76:78].strip()!='H' and l[16] in ' A']; return L,np.array([[float(l[30:38]),float(l[38:46]),float(l[46:54])] for l in L]),np.array([W[l[76:78].strip()] for l in L])
@nb.njit(fastmath=True,cache=True)
def G(HR,X,Z):
    o=np.zeros(len(HR),np.complex128)
    for i in range(len(HR)):
        a=0.;b=0.
        for j in range(len(Z)): p=6.283185307179586*(HR[i,0]*X[j,0]+HR[i,1]*X[j,1]+HR[i,2]*X[j,2]); a+=Z[j]*np.cos(p);b+=Z[j]*np.sin(p)
        o[i]=a+1j*b
    return o
@nb.njit(fastmath=True,cache=True)
def tsearch(g,ex,ey,ez,nx,ny,nz,n,E,sh):   # g[o*n+i]*ex[..,ix]*ey*ez summed over operators; correlation of |F| within shells against E
    best=-9.;bi=(0,0,0); m=len(g)//n; f=np.zeros(n)
    for ix in range(nx):
        for iy in range(ny):
            gx=g*ex[:,ix]*ey[:,iy]
            for iz in range(nz):
                sx=0.;sxx=0.;sxy=0.
                for i in range(n):
                    s=0j
                    for o in range(m): s+=gx[o*n+i]*ez[o*n+i,iz]
                    v=np.sqrt(s.real**2+s.imag**2)/sh[i]; sx+=v;sxx+=v*v;sxy+=v*E[i]
                c=(sxy/n)/np.sqrt(max(sxx/n-(sx/n)**2,1e-12))
                if c>best: best=c;bi=(ix,iy,iz)
    return best,bi
def sel(lo,hi,nmax=None):
    m=P['good']&(q>lo)&(q<hi); i=np.where(m)[0]
    if nmax and len(i)>nmax: i=np.random.default_rng(0).choice(i,nmax,replace=False)
    H=P['Hu'][i]; return H,P['F'][i],q[i],np.concatenate([H@R for R,t in OP]).astype(float),np.exp(2j*np.pi*np.concatenate([H@t for R,t in OP]))
def init(fn):
    global X0,Z,S1,S2,E,sh,ex,ey,ez,N
    _,X0,Z=read(fn); X0=X0-X0.mean(0); S1=sel(1/14,1/5.,220); S2=sel(.05,.29)
    b=np.minimum(((S1[2]-.07)/.033).astype(int),3); E=S1[1].copy()
    for k in range(4): E[b==k]=(E[b==k]-E[b==k].mean())/E[b==k].std()
    N=(27,27,13); H=S1[3]   # origin choices halve x-y together and z: x 0..1,y 0..1/2,z 0..1/2
    N=(39,20,10); ex=np.exp(2j*np.pi*np.outer(H[:,0],np.arange(39)/39));ey=np.exp(2j*np.pi*np.outer(H[:,1],np.arange(20)/40));ez=np.exp(2j*np.pi*np.outer(H[:,2],np.arange(10)/20)); global B; B=b
def one(R):
    X=X0@R.T/CELL; g=G(S1[3],X,Z)*S1[4]; n=len(E); ms=(abs(g.reshape(8,n))**2).sum(0); sh=np.array([np.sqrt(ms[B==k].mean()) for k in range(4)])[B]; c,(i,j,k)=tsearch(g,ex,ey,ez,39,20,10,n,E,sh); return c,np.array([i/39,j/40,k/20])
def ccs(p,R,t,S):
    X=X0@(Ro.from_rotvec(p[:3]*np.pi/36).as_matrix()@R).T/CELL+t+p[3:]*1./CELL; H,F,Q,HR,ph=S; f=abs((G(HR,X,Z)*ph).reshape(8,-1).sum(0)); b=np.minimum(((Q-.05)/.05).astype(int),4); return -sum((b==k).sum()*np.corrcoef(F[b==k],f[b==k])[0,1] for k in range(5) if (b==k).sum()>10)/len(F)
def ref1(a): c,R,t=a; r=minimize(ccs,np.zeros(6),args=(R,t,sel(.05,.21,260)),method='Powell',options=dict(maxfev=90,xtol=.05)); return -ccs(r.x,R,t,sel(.05,.22)),c,R,t,r.x
def ref2(a): _,c,R,t,x=a; r=minimize(ccs,x,args=(R,t,sel(.05,.25,500)),method='Powell',options=dict(maxfev=220,xtol=.02)); return -ccs(r.x,R,t,S2),c,R,t,r.x
if __name__=='__main__':
    if 'sim' in sys.argv: init(sys.argv[1]); H=P['Hu']; r=np.random.default_rng(3); R=Ro.random(random_state=5).as_matrix(); HR=np.concatenate([H@a for a,b in OP]).astype(float); ph=np.exp(2j*np.pi*np.concatenate([H@b for a,b in OP])); F=abs((G(HR,X0@R.T/CELL+r.random(3),Z)*ph).reshape(8,-1).sum(0)); P['F']=F*np.exp(.35*r.normal(size=len(F)))
    fn,out=sys.argv[1:3]; t0=time.time(); r=np.random.default_rng(7); N_=int(sys.argv[3]) if len(sys.argv)>3 else 9000
    # quasi-uniform rotations; 422 symmetry of the crystal means each is seen 8 times over
    c=(np.arange(N_)[:,None]*np.array([.8191725134,.6710436067,.5497004779])+r.random(3))%1; Q=np.c_[np.sqrt(1-c[:,0])*np.sin(2*np.pi*c[:,1]),np.sqrt(1-c[:,0])*np.cos(2*np.pi*c[:,1]),np.sqrt(c[:,0])*np.sin(2*np.pi*c[:,2]),np.sqrt(c[:,0])*np.cos(2*np.pi*c[:,2])]; Rs=Ro.from_quat(Q).as_matrix()
    with Pool(4,initializer=init,initargs=(fn,)) as p:
        A=p.map(one,Rs,chunksize=20); o=np.argsort([-a[0] for a in A])[:100]; pickle.dump((A,Rs),open(out+'.coarse','wb')); print('coarse search %.0fs'%(time.time()-t0),'top',[round(A[i][0],3) for i in o[:8]],'median %.3f'%np.median([a[0] for a in A]),flush=True); L=sorted(p.map(ref1,[(A[i][0],Rs[i],A[i][1]) for i in o],chunksize=1),key=lambda a:-a[0]); print('5 A top',[round(float(l[0]),3) for l in L[:12]],'%.0fs'%(time.time()-t0),flush=True); L=sorted(p.map(ref2,L[:16],chunksize=1),key=lambda a:-a[0])
    print('refined top',[round(float(l[0]),3) for l in L],'%.0fs'%(time.time()-t0)); pickle.dump(L,open(out+'.pkl','wb'))
    init(fn); f,_,R,t,x=L[0]; D=Ro.from_rotvec(x[:3]*np.pi/36).as_matrix()@R; Y=(X0@D.T/CELL+t+x[3:]/CELL)*CELL; LL,_,_=read(fn); open(out,'w').writelines(['CRYST1%9.3f%9.3f%9.3f  90.00  90.00  90.00 P 43 21 2     8\n'%tuple(CELL)]+[l[:30]+'%8.3f%8.3f%8.3f'%tuple(y)+'%6.2f%6.2f'%(1,15)+l[66:].rstrip()+'\n' for l,y in zip(LL,Y)]+['END\n'])

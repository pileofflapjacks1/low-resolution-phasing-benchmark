import sys; sys.path[:0]=['/home/user/pk/code']; from gate import *; os.chdir('/home/user/pap'); from feas import ops; import numba as nb; from scipy.optimize import minimize; from scipy.spatial.transform import Rotation as Ro; from multiprocessing import Pool
at=[(float(l[30:38]),float(l[38:46]),float(l[46:54]),l[76:78].strip(),float(l[60:66])) for l in open('9nae.ent') if l.startswith('ATOM') and l[16] in ' A']; Z=np.array([{'C':2.5,'N':2.2,'O':2.0,'S':5.2}.get(a[3],2.) for a in at]); X0=np.array([a[:3] for a in at]); cm=X0.mean(0)
P=pickle.load(open(sys.argv[1],'rb')); q=np.linalg.norm(P['Hu']@P['B'].T,axis=1); OP=ops('P212121')
def setup(lo,hi):
    m=P['good']&(q>lo)&(q<hi); H=P['Hu'][m]; F=P['F'][m]; Q=q[m]; HR=np.concatenate([H@R for R,t in OP]).astype(float); ph=np.concatenate([2*np.pi*(H@t) for R,t in OP]); return H,F,Q,HR,ph
@nb.njit(fastmath=True,cache=True)
def sf(HR,ph,X,Z,n):
    re=np.zeros(n);im=np.zeros(n)
    for i in range(len(HR)):
        a=0.;b=0.
        for j in range(len(Z)):
            p=6.283185307179586*(HR[i,0]*X[j,0]+HR[i,1]*X[j,1]+HR[i,2]*X[j,2])+ph[i]; a+=Z[j]*np.cos(p);b+=Z[j]*np.sin(p)
        re[i%n]+=a;im[i%n]+=b
    return np.sqrt(re*re+im*im)
def ccf(F,G,Q,b):
    r=0;n=0
    for i in range(b.max()+1):
        m=b==i
        if m.sum()>10: r+=m.sum()*np.corrcoef(F[m],G[m])[0,1];n+=m.sum()
    return r/n
CELL=np.array([float(c) for c in os.environ['CELL'].split(',')])
def cost(p,S,cell=CELL):
    H,F,Q,HR,ph=S; X=((X0-cm)@Ro.from_rotvec(p[:3]*np.pi/180*5).as_matrix().T+cm+p[3:])/cell; b=np.minimum(((Q-.05)/.05).astype(int),5); return -ccf(F,sf(HR,ph,X,Z,len(H)),Q,b)
def run(s):
    S=setup(.05,.22); r=np.random.default_rng(s); p=np.zeros(6) if s==0 else np.r_[r.normal(size=3)*1.5,r.normal(size=3)*1.5]; a=minimize(cost,p,args=(S,),method='Powell',options=dict(maxfev=350,xtol=.02)); return a.fun,a.x
if __name__=='__main__':
    S=setup(.05,.22); S2=setup(.05,.33); print(sys.argv[1],'as deposited: to 4.5 A %.3f, to 3 A %.3f'%(-cost(np.zeros(6),S),-cost(np.zeros(6),S2)),flush=True)
    with Pool(4) as p: R=[(0,np.zeros(6))]
    for f,x in R[:5]: print('cc %.3f'%-f,'to 3 A %.3f'%-cost(x,S2),'rot deg',(x[:3]*5).round(1),'shift',x[3:].round(2))
    a=minimize(cost,R[0][1],args=(S2,),method='Powell',options=dict(maxfev=220,xtol=.02)); x=a.x; print('final to 3 A %.3f'%-a.fun,(x[:3]*5).round(2),x[3:].round(2))
    X=(X0-cm)@Ro.from_rotvec(x[:3]*np.pi/36).as_matrix().T+cm+x[3:]; i=0; out=['CRYST1%9.3f%9.3f%9.3f  90.00  90.00  90.00 P 21 21 21    4\n'%tuple(CELL)]
    for l in open('9nae.ent'):
        if l.startswith('ATOM') and l[16] in ' A': out.append(l[:30]+'%8.3f%8.3f%8.3f'%tuple(X[i])+l[54:]); i+=1
    open(sys.argv[2],'w').writelines(out+['END\n'])

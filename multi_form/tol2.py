"""coarse-to-fine: tol2.py kind,ang,shift,seed[,dstart] ..."""
import warnings; warnings.filterwarnings('ignore')
import tol; from tol import *
B0=tol.b.copy(); T0=truth.copy(); S2=info[:,1].copy(); FORM=info[:,0].copy(); FULL=[dict(f) for f in FM]; exact=[(f['R'],f['t']) for f in FM]
def setres(d):
    keep=S2<=1/d**2+1e-9; tol.b=B0[keep]; tol.truth=T0[keep]; tol.N=int(keep.sum()); fk=FORM[keep]
    for i,(f,F) in enumerate(zip(FM,FULL)): kk=keep[FORM==i]; f['H']=F['H'][kk]; f['W']=F['W'][kk]; f['k']=fk==i
    tol.dmin=d
def run(kind,ang,sh,seed,ds,verbose=True):
    rng=np.random.default_rng(1000+seed); P=[]
    for f in FM:
        a=rng.normal(size=3);a/=np.linalg.norm(a);v=rng.normal(size=3);v/=np.linalg.norm(v); P.append((Rot.from_rotvec(a*np.radians(ang)).as_matrix()@f['R'],f['t']+sh*v))
    for d in ds:
        setres(d); t0=time.time(); G=outline(kind); cand=[P]; nrep=4 if d>=5 else 2 if d>=4 else 1
        for r in range(nrep):
            Q,C=setup(G,P); y,c,R,r0=solve(Q,rng,32 if d>=5 else 16,300); j=np.argmin(R); e,per=score(y[:,j])
            print('%s %g/%g draw %d | %4.1f A pass %d data/par %.1f misfit %.3f phase err %.0f random %.0f | position err %s | %.0fs'%(kind,ang,sh,seed,d,r,tol.N/Q.shape[1],R[j],e,score(r0)[0],perr(P),time.time()-t0),flush=True)
            if not(d==ds[-1] and r==nrep-1): P=refine(G,C@c[:,j],P,6)
    return e
if __name__=='__main__':
    for job in sys.argv[1:]:
        q=job.split(','); ds=[x for x in(10,8,6,5,4,3.) if x<=float(q[4] if len(q)>4 else 10) and x>=float(q[5] if len(q)>5 else 3)]; run(q[0],float(q[1]),float(q[2]),int(q[3]),ds)

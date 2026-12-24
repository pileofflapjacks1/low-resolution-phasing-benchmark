"""position search by basin hopping at low resolution, then coarse-to-fine. tol3.py kind,ang,shift,seed"""
from tol2 import *
def rv(rng,s): return s*rng.normal(size=3)/np.sqrt(3)
def local(kind_G,P,rng,npass,ns,ni=150):
    best=None
    for r in range(npass+1):
        Q,C=setup(kind_G,P); y,c,R,_=solve(Q,rng,ns,ni); j=np.argmin(R)
        if best is None or R[j]<best[0]: best=(R[j],P,y[:,j])
        if r<npass: P=refine(kind_G,C@c[:,j],P,3)
    return best
def hop(kind,d,start,rng,nh,T,npass):
    setres(d); G=outline(kind); cur=[local(G,P,rng,npass,16) for P in start]; cur=min(cur,key=lambda q:q[0]); pool=[cur]; acc=0
    for i in range(nh):
        P=list(cur[1]); big=rng.random()<.5
        for f in (rng.choice(6,rng.integers(1,3),replace=False) if big else range(6)):
            a,s=(6,2.5) if big else (2.5,.8); R,t=P[f]; P[f]=(Rot.from_rotvec(np.radians(rv(rng,a))).as_matrix()@R,t+rv(rng,s))
        new=local(G,P,rng,npass,12)
        if new[0]<cur[0] or rng.random()<np.exp((cur[0]-new[0])/T): cur=new; acc+=1; pool.append(new)
    pool.sort(key=lambda q:q[0]); return pool,acc/max(1,nh)
def main(kind,ang,sh,seed,h10=400,h8=120):
    rng=np.random.default_rng(1000+seed); P=[]
    for f in FM:
        a=rng.normal(size=3);a/=np.linalg.norm(a);v=rng.normal(size=3);v/=np.linalg.norm(v); P.append((Rot.from_rotvec(a*np.radians(ang)).as_matrix()@f['R'],f['t']+sh*v))
    tag='%s %g/%g draw %d'%(kind,ang,sh,seed); t0=time.time(); print(tag,'start position err',perr(P),flush=True)
    for d,nh in((10,h10),(8,h8)):
        pool,acc=hop(kind,d,[P] if d==10 else [q[1] for q in pool[:6]],rng,nh,.004,1)
        print(tag,'| hop %g A acc %.2f | top5 misfit:err:pos '%(d,acc),' '.join('%.3f:%.0f:%s;'%(q[0],score(q[2][:,None][:,0])[0],perr(q[1])) for q in pool[:5]),'%.0fs'%(time.time()-t0),flush=True)
    P=pool[0][1]
    for d,nr in((6,3),(5,3),(4,2),(3.,1)):
        setres(d); G=outline(kind)
        for r in range(nr):
            Q,C=setup(G,P); y,c,R,r0=solve(Q,rng,16,300); j=np.argmin(R)
            print('%s | %g A pass %d misfit %.3f phase err %.0f random %.0f | pos %s | %.0fs'%(tag,d,r,R[j],score(y[:,j])[0],score(r0)[0],perr(P),time.time()-t0),flush=True)
            if not(d==3 and r==nr-1): P=refine(G,C@c[:,j],P,5)
if __name__=='__main__':
    for job in sys.argv[1:]: q=job.split(','); main(q[0],float(q[1]),float(q[2]),int(q[3]),*[int(x) for x in q[4:]])

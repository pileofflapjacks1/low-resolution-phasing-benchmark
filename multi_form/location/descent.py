"""simulated data, right facing given: from n forms placed right and the rest at random clash-free centres, does
one-form-at-a-time improvement (shortlist from the density of the other forms, choice by misfit) reach the truth?"""
from jointrrr import *
N='4lzt,1ps5,2pc2,193l,8dz7,1aki,2fbb'.split(','); al=list(range(7))
def job(a):
    d,ok,seed=a; S=Set(N,'193l','rot_lyso9.npz','S3'); j=J(S,d,S.trueO,al); r=j.r; rng=np.random.default_rng(seed); nr=j.nearest(); t0=time.time()
    js={i:(nr[i] if i in ok else int(rng.integers(len(j.C[i])))) for i in al}; ev=lambda q,ns=12:(lambda R,rho,u:(R.min(),rho[:,np.argmin(R)]))(*r.solve([j.C[i][q[i]] for i in al],al,rng,ns,100,20))
    cur=ev(js,24)[0]; true=ev(nr,24)[0]; start=cur; first=None; miss=0; n=0
    order=[i for i in al if len(j.C[i])>1]
    while miss<len(order) and time.time()-t0<130:
        i=order[n%len(order)]; n+=1; oth=[k for k in al if k!=i]; R,rho,_=r.solve([j.C[k][js[k]] for k in al],oth,rng,24,100,20); c=set()
        for b in np.argsort(R)[:3]: v=r.tf(i,rho[:,b],j.C[i]); c|=set(np.argsort(-v)[:12].tolist())
        res=sorted((ev({**js,i:q})[0],q) for q in c); v=[(ev({**js,i:q},24)[0],q) for _,q in res[:4]]; v=min(v)
        if v[0]<cur-.002: js[i]=v[1]; cur=v[0]; miss=0
        else: miss+=1
    e=j.dist(js); return d,ok,seed,start,cur,true,e,sum(x<3.5 for k,x in e.items() if k!='4lzt'),n,time.time()-t0
if __name__=='__main__':
    sets=[[1,2,3,4,5],[1,2,4,5,6],[3,4,5,6],[1,2,3,4],[1,2,5,6],[3,4,5],[1,2,3],[1,2,4],[1,2],[]]
    with Pool(4) as p:
        for r in p.imap(job,[(10,o,s) for o in sets for s in (1,2,3)]): print('%g A, %d of 6 right at start %s seed %d | misfit %.3f -> %.3f (truth %.3f) | right at end %d | errors %s | %d steps %.0fs'%(r[0],len(r[1]),[N[i] for i in r[1]],r[2],r[3],r[4],r[5],r[7],list(r[6].values()),r[8],r[9]),flush=True)

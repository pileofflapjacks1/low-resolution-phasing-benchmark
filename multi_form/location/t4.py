from core import *; import pack
N='193l,8dz7,1aki,2fbb'.split(','); S=Set(N,'193l','rot_lyso9.npz','S3'); rng=np.random.default_rng(1)
with contextlib.redirect_stdout(io.StringIO()): g,_=load(['4lzt'],'193l',5.)
S.trueO=g[0]['R']; tt=[S.truet(i) for i in range(4)]; PF=[pack.Form(f) for f in S.F]
Xp=outline(S.xyz,17500,20,1.5)
def ok(O,lim=.07):
    c=[]
    for f,p,Q in zip(S.F,PF,S.Q): ov,_=p.overlap(Xp@(Q@O).T); c.append(((p.T/p.dim)@f['orth'].T)[ov<lim])
    return c
u=lambda s:(lambda v:s*v/np.linalg.norm(v))(rng.normal(size=3))
for d in(10,8):
  for face in (0,15,30):
    O=Rot.from_rotvec(np.radians(u(face) if face else np.zeros(3))).as_matrix()@S.trueO; C=ok(O); r=Res(S,d,outline(S.xyz,22100,20,d/2),O)
    for use in ([0,3],[0,1,3],[0,2,3],[0,1,2,3]):
        n=40; ri=[];wr=[];one=[]; t0=time.time(); tfr={i:[] for i in range(4) if i not in use}
        for _ in range(n):
            near=[t+u(1.2) for t in tt]; R,rho,_u=r.solve(near,use,rng,8,80,15); ri.append(R.min())
            if _<12:
                for i in tfr: c=np.concatenate([near[i][None],C[i][rng.integers(len(C[i]),size=1000)]]); v=r.tf(i,rho[:,np.argmin(R)],c); tfr[i].append(int((v>v[0]).sum()))
            rnd=[c[rng.integers(len(c))] for c in C]; wr.append(r.solve(rnd,use,rng,8,80,15)[0].min()); k=use[rng.integers(len(use))]; w=list(near); w[k]=rnd[k]; one.append(r.solve(w,use,rng,8,80,15)[0].min())
        ri,wr,one=map(np.array,(ri,wr,one)); print('%g A facing off %d forms %s | right(1.2A off) %.3f(%.3f) one wrong %.3f(%.3f) all wrong %.3f(%.3f) min %.3f | median right beats %.0f%% of wrong, z %.1f | TF ranks/1000 of missing %s | %.3fs/solve'%(d,face,[N[i] for i in use],ri.mean(),ri.std(),one.mean(),one.std(),wr.mean(),wr.std(),wr.min(),100*(wr>np.median(ri)).mean(),(wr.mean()-ri.mean())/wr.std(),{N[i]:sorted(v) for i,v in tfr.items()},(time.time()-t0)/n/3),flush=True)
  print('packing-ok centres on 2 A grid',[len(c) for c in C])

"""main.py weights judge out nper"""
from full import *
P,phi,ok=load(sys.argv[1],sys.argv[2]); O=P['OB']; n=len(O['g']); ci=O['ci']; jj=O['jj']; ii=np.bincount(jj,abs(O['C'])**2,n)/O['v']*ok[O['fam']]; NC=ci.max()+1; o=np.concatenate([(lambda m:m[np.argsort(-ii[m])[:int(sys.argv[4])]])(np.where(ci==c)[0]) for c in range(NC)])
F=Full(P,phi); r=np.random.default_rng(11); cen=P['cen']; rnd=lambda:np.where(cen,np.pi*r.integers(0,2,P['nu']),r.random(P['nu'])*2*np.pi); R=[rnd() for _ in range(4)]; sets=[F.withphase(phi)]+[F.withphase(x+a) for x in R for a in (0,np.pi)]+[F.withphase(rnd())]
Ts=[200,400,800,1600,3000]; mos=[.001,.003]
def f(j): return F.run(j,sets,Ts,mos,60).astype(np.float32)
t=time.time()
with get_context('fork').Pool(4) as p: Q=np.array(p.map(f,o,chunksize=16))
np.savez(sys.argv[3],o=o,Q=Q); print('done %.0fs'%(time.time()-t))

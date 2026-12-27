import full; from full import *
P,phi,ok=load('ly.pkl','/home/user/ly/ref/judge_r.pdb'); O=P['OB']; n=len(O['g']); jj=O['jj']; t3=O['sa']*phi[O['fa']]+O['sq']*phi[O['fq']]+O['sG']*phi[O['fg']]+O['ph']; C=O['C']*np.exp(1j*t3); pr=np.bincount(jj,C.real,n); info=np.bincount(jj,abs(O['C'])**2,n)/O['v']; T=P['T'][O['ci']]; rel=pr/O['mu']; ci=O['ci']; ii=info*ok[O['fam']]; o=np.concatenate([(lambda m:m[np.argsort(-ii[m])[:200]])(np.where(ci==c)[0]) for c in range(ci.max()+1)]); r=np.random.default_rng(0); from phase import coeffs
def grid(n): full.x_=np.linspace(-1,1,n); full.GR=.0004*np.sinh(full.x_*3.); full.GW=np.gradient(full.GR); full.YN=np.random.default_rng(0).permutation(np.random.default_rng(1).normal(size=n))
F=Full(P,phi); U=F.withphase(phi);Up=F.withphase(phi+np.pi); print('u/thickness: median u of strong %.1e'%np.median(F.uh[F.uh>0]),'max %.1e'%F.uh.max())
def f(a):
    j,ng,sc,m=a; grid(ng); w=F.run(j,[U*sc,Up*sc],[T[j],1000.],[m],60)[:,0]; q=(w[0]-w[1])/(w[0]+w[1])/sc; return q
with get_context('fork').Pool(4) as p:
    for lo,hi in ((0,300),(1500,9000)):
        J=r.choice(o[(T[o]>=lo)&(T[o]<=hi)],48,replace=False); x={}
        for k,(ng,sc,m) in dict(w25=(25,.03,.001),w101=(101,.03,.001),w101m0=(101,.03,0.),f25=(25,1.,.001),f101=(101,1.,.001)).items(): x[k]=np.array(p.map(f,[(j,ng,sc,m) for j in J],chunksize=4))
        print('T %d-%d'%(lo,hi),{k:(round(float(np.corrcoef(v[:,0],rel[J])[0,1]),2),round(float(v[:,0].std()),2)) for k,v in x.items()},'three-beam size %.2f'%rel[J].std(),'f25 vs f101 %.2f; at T=1000 %.2f'%(np.corrcoef(x['f25'][:,0],x['f101'][:,0])[0,1],np.corrcoef(x['f25'][:,1],x['f101'][:,1])[0,1]),'weak vs full %.2f'%np.corrcoef(x['w101'][:,0],x['f101'][:,0])[0,1])
z=lambda d:d.sum()/np.sqrt((d**2).sum()); print('z by crystal on the 200 best each',[round(float(z((O['g']*pr)[o[ci[o]==c]])),1) for c in range(32)]); print('T',P['T'].astype(int))

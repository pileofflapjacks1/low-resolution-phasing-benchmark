from full import *
P,phi,ok=load('ly.pkl','/home/user/ly/ref/judge_r.pdb'); O=P['OB']; F=Full(P,phi); n=len(O['g']); jj=O['jj']; t3=O['sa']*phi[O['fa']]+O['sq']*phi[O['fq']]+O['sG']*phi[O['fg']]+O['ph']; C=O['C']*np.exp(1j*t3); pr=np.bincount(jj,C.real,n); info=np.bincount(jj,abs(O['C'])**2,n)/O['v']
good=ok[O['fam']]; o=np.argsort(-info*good); print('obs',n,'share of information in top 3000/6000/12000',[round(float(np.sort(info*good)[::-1][:k].sum()/info.sum()),2) for k in (3000,6000,12000)]); z=lambda d:d.sum()/np.sqrt((d**2).sum()); print('three-beam z all %.1f'%z(O['g']*pr),'top 6000 %.1f'%z((O['g']*pr)[o[:6000]]))
r=np.random.default_rng(0); J=r.choice(o[:6000],60,replace=False); U=F.withphase(phi); Up=F.withphase(phi+np.pi); mo=[.001]
def f(j):
    T=[P['T'][O['ci'][j]]]; w=F.run(j,[U*.03,Up*.03],T,mo,50)[:,0,0]; a=F.run(j,[U,Up],T,mo,50)[:,0,0];b=F.run(j,[U,Up],T,mo,80)[:,0,0]; c=F.run(j,[U,Up],T,mo,120)[:,0,0]; return [(w[0]-w[1])/(w[0]+w[1])/.03]+[(q[0]-q[1])/(q[0]+q[1]) for q in (a,b,c)]
t0=time.time(); 
with get_context('fork').Pool(4) as p: R=np.array(p.map(f,J,chunksize=3))
print('%.0fs'%(time.time()-t0)); rel=pr[J]/O['mu'][J]
print('weak limit vs three-beam: cc %.2f slope %.2f'%(np.corrcoef(R[:,0],rel)[0,1],(R[:,0]*rel).sum()/(rel**2).sum()),'| full 50/80/120 beams vs three-beam cc',[round(float(np.corrcoef(R[:,k],rel)[0,1]),2) for k in (1,2,3)],'| 50 vs 120 cc %.2f, 80 vs 120 %.2f'%(np.corrcoef(R[:,1],R[:,3])[0,1],np.corrcoef(R[:,2],R[:,3])[0,1]),'size rms full %.3f three %.3f'%(R[:,3].std(),rel.std()))

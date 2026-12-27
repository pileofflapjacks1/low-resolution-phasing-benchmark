from full import *
P,phi,ok=load(sys.argv[1],sys.argv[2]); O=P['OB']; Z=np.load(sys.argv[3]); o=Z['o'];Q=Z['Q'].astype(float); g=O['g'][o]; mu=O['mu'][o]; ci=O['ci'][o]; L=O['L'][o]; fam=O['fam'][o]; NC=ci.max()+1; jj=O['jj']; n=len(O['g']); t3=O['sa']*phi[O['fa']]+O['sq']*phi[O['fq']]+O['sG']*phi[O['fg']]+O['ph']; pr=np.bincount(jj,(O['C']*np.exp(1j*t3)).real,n)[o]
r=np.random.default_rng(9); pf=np.where(P['cen'],np.pi*r.integers(0,2,P['nu']),r.random(P['nu'])*2*np.pi); t3=O['sa']*pf[O['fa']]+O['sq']*pf[O['fq']]+O['sG']*pf[O['fg']]+O['ph']; prs=np.bincount(jj,(O['C']*np.exp(1j*t3)).real,n)[o]
def zz(d,s): 
    per=[d[s&(ci==c)].sum()/np.sqrt((d[s&(ci==c)]**2).sum()) for c in range(NC)]; return sum(per)/np.sqrt(NC),d[s].sum()/np.sqrt((d[s]**2).sum()),per
ev=fam%2==0; al=ev|~ev; print('three-beam: even %.1f/%.1f odd %.1f/%.1f all %.1f/%.1f'%(*zz(g*pr,ev)[:2],*zz(g*pr,~ev)[:2],*zz(g*pr,al)[:2]),'random phases all %.1f/%.1f'%zz(g*prs,al)[:2])
def sig(k,m,t):
    base=Q[:,1:9,m,t].mean(1); D=np.zeros(len(o))
    for c in range(NC):
        s=ci==c; a=base[s]/L[s]; w=1/O['v'][o][s]; sc=(w*mu[s]*a).sum()/(w*a*a).sum(); D[s]=sc*(Q[s,k,m,t]-base[s])/L[s]
    return g*D
B=None
for m in range(2):
    for t,T in enumerate((200,400,800,1600,3000)):
        a=zz(sig(0,m,t),ev)[:2]; b=zz(sig(0,m,t),~ev)[:2]; s=zz(sig(9,m,t),al)[:2]; rel=np.corrcoef(sig(0,m,t),g*pr)[0,1]; print('mosaic %d T %d: even %.1f/%.1f odd %.1f/%.1f all %.1f/%.1f scrambled all %.1f/%.1f'%(m,T,*a,*b,*zz(sig(0,m,t),al)[:2],*s)); B=max(B or (-9,),(a[0],m,t,T))
print('chosen on even',B,'odd ratio primary %.2f pooled %.2f'%tuple(zz(sig(0,B[1],B[2]),~ev)[i]/zz(g*pr,~ev)[i] for i in (0,1))); print('per sweep full',np.round(zz(sig(0,B[1],B[2]),al)[2],1))

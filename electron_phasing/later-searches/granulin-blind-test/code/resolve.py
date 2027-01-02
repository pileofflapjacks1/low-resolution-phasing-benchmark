"""resolve.py in.pkl out.pkl : choose between the two indexings (h,k,l) and (k,h,-l) of point group 23 from agreement between crystals only (Brehm-Diederichs style); writes the pairwise result"""
import sys,pickle,numpy as np; from sspence.symmetry import SymMap,canon_key
X=pickle.load(open(sys.argv[1],'rb')); S=SymMap('I 2 3'); M=np.array([[0,1,0],[1,0,0],[0,0,-1]]); n=len(X)
def tab(x,f):
    m=x['q']<1/3.; h=np.rint(x['h'][m]).astype(int); h=h@M.T if f else h; I=x['I'][m]*np.abs(x['D'][m]) if 'lp' not in x else x['I'][m]*x['lp'][m]; b=np.digitize(x['q'][m],[.08,.12,.15,.18,.2,.22,.24,.26,.28,.3,.32]); e=np.zeros(len(I))
    for i in np.unique(b): e[b==i]=np.sqrt(np.clip(I[b==i]/max(I[b==i].mean(),1e-9),0,None)); e[b==i]-=e[b==i].mean()
    k=canon_key(S.map(h)['asu']); u,i=np.unique(k,return_inverse=True); return u,np.bincount(i,e)/np.bincount(i)
T=[[tab(x,f) for f in (0,1)] for x in X]; same=np.zeros((n,n));opp=np.zeros((n,n));N=np.zeros((n,n))
def cc(a,b): _,i,j=np.intersect1d(a[0],b[0],return_indices=True); return (np.corrcoef(a[1][i],b[1][j])[0,1],len(i)) if len(i)>20 else (0,0)
for i in range(n):
    for j in range(i): c,m=cc(T[i][0],T[j][0]); d,m2=cc(T[i][0],T[j][1]); same[i,j]=same[j,i]=c;opp[i,j]=opp[j,i]=d;N[i,j]=N[j,i]=min(m,m2)
G=(same-opp)*np.sqrt(N); best=None; r=np.random.default_rng(1); hits=[]
for t in range(200):
    s=r.choice([-1,1],n)
    for _ in range(200):
        g=s*(G@s); k=g.argmin()
        if g[k]>=0: break
        s[k]*=-1
    s=s*s[0]; v=s@G@s/2; hits.append((round(v,3),tuple(s)))
    if best is None or v>best[0]+1e-9: best=(v,s.copy())
v,s=best; mg=s*(G@s); sec=max([h[0] for h in hits if h[1]!=tuple(s)],default=np.nan); print('best %.1f, next different choice %.1f, reached by %d of 200 starts'%(v,sec,sum(h[1]==tuple(s) for h in hits)))
Z=[]
for i in range(n):
    o=s*s[i]; m=[j for j in range(n) if j!=i]; a=np.average([same[i,j] if o[j]>0 else opp[i,j] for j in m],weights=N[i,m]+1e-9); b=np.average([opp[i,j] if o[j]>0 else same[i,j] for j in m],weights=N[i,m]+1e-9); Z.append((a,b)); print(X[i]['run'],'choice',int(s[i]<0),'agreement chosen %.2f other %.2f margin %.1f shared %d'%(a,b,mg[i],np.median(N[i,m])))
if 'flip' in X[0]: t=np.array([1-2*int(x['flip']) for x in X]); print('TEST right choices',max((s==t).sum(),(s==-t).sum()),'of',n)
for x,k in zip(X,s):
    x['choice']=int(k<0)
    if k<0: x['h']=(np.rint(x['h']).astype(int)@M.T).astype(float); x['A']=x['A']@np.linalg.inv(M)
for x,(a,b) in zip(X,Z): x['agree']=a; x['other']=b
pickle.dump(X,open(sys.argv[2],'wb'))

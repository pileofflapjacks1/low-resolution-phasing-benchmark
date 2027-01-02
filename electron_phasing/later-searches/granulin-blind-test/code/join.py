"""join.py out nn.. : frame rule (stop when the mean signal/noise of the 3 to 4 A spots falls under half of its first-three-frame value), low-angle and noisy-background spots dropped, as in clean.py"""
import sys,pickle,numpy as np; X=[]
for r in sys.argv[2:]:
    try: x=pickle.load(open('/home/user/gr/L_%s.pkl'%r,'rb'))[0]
    except Exception: print(r,'no table'); continue
    f=np.floor(x['frame']).astype(int); m=(x['q']>1/4)&(x['q']<1/3); snr=x['I']/np.sqrt(x['V']); N=f.max()+1; S=np.array([snr[m&(f==i)].mean() if (m&(f==i)).sum()>5 else np.nan for i in range(N)]); a=np.flatnonzero(np.isfinite(S))[0]; r0=np.nanmean(S[a:a+3]); sm=np.array([np.nanmean(S[i:i+3]) if i+1<N else np.nan for i in range(N)]); bad=[i for i in range(a+1,N-1) if sm[i]<.5*r0]; cut=min(max(bad[0]+1 if bad else N,a+4),24); ok=(f<cut)&(x['q']>1/22)
    s=np.sqrt(x['bgv']); b=np.digitize(x['q'],[.1,.15,.2,.25,.3,.35,.4]); md=np.ones(len(s))
    for i in np.unique(b): md[b==i]=np.median(s[b==i])
    ok&=s<10*md; n=len(ok); print(r,'frames %d to %d'%(a,cut),'first S/N %.2f'%r0,'by 3 frames',np.round(sm[a::3],2),'spots',ok.sum(),'to 3 A',(ok&(x['q']<1/3)).sum(),'S/N to 3 A %.2f'%snr[ok&(x['q']<1/3)].mean())
    for k,v in x.items():
        if hasattr(v,'shape') and v.shape[:1]==(n,): x[k]=v[ok]
    x['run']=r; X.append(x)
pickle.dump(X,open(sys.argv[1],'wb'))

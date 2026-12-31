"""drop reflections under the direct beam (d > 22 A) and those whose background noise is > 10x the typical value at that angle; write L2 (as stored) and L2m (mirrored)"""
import pickle,numpy as np
X=pickle.load(open('L.pkl','rb')); tot=drop=0
for x in X:
    s=np.sqrt(x['bgv']); b=np.digitize(x['q'],[.1,.15,.2,.25,.3,.35,.4]); md=np.ones(len(s))
    for i in np.unique(b): md[b==i]=np.median(s[b==i])
    ok=(x['q']>1/22)&(s<10*md); tot+=len(ok); drop+=(~ok).sum(); n=len(ok)
    for k,v in x.items():
        if hasattr(v,'shape') and v.shape[:1]==(n,): x[k]=v[ok]
print('dropped',drop,'of',tot); pickle.dump(X,open('L2.pkl','wb'))
for x in X:
    a=x['axis']/np.linalg.norm(x['axis']); D=np.eye(3)-2*np.outer(a,a); x['A']=-np.einsum('ij,njk->nik',D,x['A']); x['h']=-x['h']; x['s0']=D@x['s0']; x['axis']=-D@x['axis']
pickle.dump(X,open('L2m.pkl','wb'))

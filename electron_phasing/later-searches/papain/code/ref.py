"""agreement of each series with the published data sets (deposited amplitudes) : processing check"""
import sys; sys.path[:0]=['/home/user/ed/code','/home/user/feas']; import pickle,numpy as np,gemmi; from feas import sym,ops
O=ops('P212121'); D={}
for p in '9nag 9nax 9n9d 9nar'.split():
    b=gemmi.as_refln_blocks(gemmi.cif.read('/home/user/srch/r%s.ent'%p))[0]; L=b.column_labels(); c=[x for x in ('F_meas_au','F_meas','intensity_meas','F_squared_meas') if x in L][0]; v=np.array(b.make_float_array(c)); v=np.sqrt(np.clip(v,0,None)) if 'int' in c or 'sq' in c else v; d=b.make_d_array(); ok=np.isfinite(v)&(d>3)&(d<18); D[p]=dict(zip(sym(b.make_miller_array()[ok],O)[1],zip(v[ok],1/d[ok])))
for f in sys.argv[1:]:
    x=pickle.load(open(f,'rb'))[0]; m=(x['q']<1/3)&(x['q']>1/18); k=sym(x['h'][m],O)[1]; J=x['I'][m]*abs(x['D'][m]); q=x['q'][m]; u,i=np.unique(k,return_inverse=True); n=np.bincount(i); a=np.sqrt(np.clip(np.bincount(i,J)/n,0,None)); T=dict(zip(u,zip(a,np.bincount(i,q)/n))); out=[]
    for p,R in D.items():
        K=list(T.keys()&R.keys()); A=np.array([T[z][0] for z in K]);B=np.array([R[z][0] for z in K]);Q=np.array([T[z][1] for z in K]); out.append(round(float(sum(np.corrcoef(A[i],B[i])[0,1]*len(i) for i in np.array_split(np.argsort(Q),6))/len(K)),2))
    print(x['run'],len(u),'agreement with published',dict(zip(D,out)))

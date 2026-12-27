"""prep.py exported.pkl out dmin nfam runs(comma)|all [shuffleseed]"""
import sys,pickle,time,numpy as np; sys.path[:0]=['/home/user/pk/code','/home/user/ed/code']; sys.path.insert(0,'/home/user/fs'); from pipe5 import prepare
X=pickle.load(open(sys.argv[1],'rb')); dm=float(sys.argv[3]); nf=int(sys.argv[4]) or None; R=sys.argv[5]; X=[x for x in X if R=='all' or x['run'] in R.split(',')]; t=time.time()
import os; cell=[float(c) for c in os.environ.get("CELL","68.1,68.1,104").split(",")]+[90,90,90]; cr=[]
for x in X:
    m=x['q']<1/dm; sc=1e-2; cr.append(dict(run=x['run'],mos=min(.4,max(.03,x['sig_m'])),axis=x['axis'],k0=x['s0'],Aobs=x['A'][m],obs=np.c_[x['h'],x['phi'],x['I']*sc,np.sqrt(x['V'])*sc][m]))
comp={k:8*v for k,v in dict(C=1234,N=345,O=650,S=14).items()}
P=prepare(cr,cell,'P43212',dm,comp,Bfix=10.,nfam=nf); P['runs']=[x['run'] for x in X]; pickle.dump(P,open(sys.argv[2],'wb')); print('done',time.time()-t,'triplets',len(P['W']),'obs used',len(P['OB']['e']))

"""set 2 subsets of N crystals, weights made from those crystals only (flips as fixed on 2026-12-24)"""
import sys,json; sys.path.insert(0,'/home/user/ed/code'); import pipe3,pickle,numpy as np
from pipe3 import *; from assemble import *
N=int(sys.argv[1]); allr=pickle.load(open('/home/user/ed/out/set2.pkl','rb'))['runs']; k=np.random.default_rng(2027).permutation(len(allr))[:N]; runs=[allr[i] for i in k]
X=load('/tmp/m.pkl',2.0,verbose=False); X=[x for x in X if x['run'] in runs]
P=prepare(tocr(X),CELL,2.0,dict(C=404,N=110,O=128,S=12),Bfix=4.,verbose=False); P['runs']=runs; pickle.dump(P,open('/home/user/ed/out/T%d_ob.pkl'%N,'wb')); print('done',N,len(X),runs,'triplets',len(P['W']),'reflections',int(P['good'].sum()))

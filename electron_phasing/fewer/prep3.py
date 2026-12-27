import sys,pickle; sys.path.insert(0,'/home/user/ed/code'); from assemble import *; from pipe3 import *
runs=open('/home/user/ed/%s.txt'%sys.argv[1]).read().split(); X=[x for x in load('/tmp/m.pkl',2.0,verbose=False) if x['run'] in runs]
P=prepare(tocr(X),CELL,2.0,dict(C=404,N=110,O=128,S=12),Bfix=4.,verbose=False); P['runs']=runs; pickle.dump(P,open('/home/user/ed/out/%s_ob.pkl'%sys.argv[1],'wb')); print('done',len(P['OB']['C']))

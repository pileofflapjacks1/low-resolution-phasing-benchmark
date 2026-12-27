"""usage: half.py exported.pkl out.pkl [shuffleseed] ; prepare triplet weights for one set of crystals"""
import sys,time; sys.path.insert(0,'/home/user/ed/code'); from assemble import *; from pipe import *
def prep(X,shuffle=None,dmin=2.0): return prepare(tocr(X),CELL,dmin,dict(C=404,N=110,O=128,S=12),shuffle=shuffle,Bfix=4.)
if __name__=='__main__':
    X=[x for x in load(sys.argv[1],dmin=2.0,verbose=False) if x['ccin']>.2]; t=time.time(); P=prep(X); print('prep',round(time.time()-t)); pickle.dump(P,open(sys.argv[2],'wb')); W=P['W']; print(len(W),'triplets',abs(W).sum(),'rms',np.sqrt((abs(W)**2).sum()),P['T'])

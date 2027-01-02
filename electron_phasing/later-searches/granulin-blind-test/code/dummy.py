import sys; sys.path[:0]=['/home/user/cg','/home/user/sp','/home/user/pk/code']; G='/home/user/gr/w/'; from beam5 import *
P=pickle.load(open(G+sys.argv[1],'rb')); o=ordering(P,1024); o=o[np.isin(o,P['tri'][abs(P['W'])>0])]; np.savez(G+'dummy.npz',o=o,Z=np.ones((len(o),64),complex),es=np.array([2665-12.3,2665+12.3]))
W=P['W']; print('nu',P['nu'],'centric in 1024',P['cen'][o].sum(),'hmm',len(W),'rows',np.percentile(abs(W),[50,90,99,100]))

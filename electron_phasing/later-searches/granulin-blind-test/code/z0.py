import pickle,sys,numpy as np
for f in sys.argv[1:]:
    P=pickle.load(open(f,'rb')); W=P['W']; t=P['tri']; r=np.argsort(np.argsort(-P['F'])); n=np.sqrt((abs(W)**2).sum()/2)
    k=(t[:,0]==t[:,1])|(t[:,1]==t[:,2])|(t[:,0]==t[:,2]); print(f.split('/')[-1],'all-phases-zero score in random spreads %.1f'%(W.real.sum()/n),'same-family links %.1f'%(W[k].real.sum()/np.sqrt((abs(W[k])**2).sum()/2)),'without them %.1f'%(W[~k].real.sum()/np.sqrt((abs(W[~k])**2).sum()/2)))

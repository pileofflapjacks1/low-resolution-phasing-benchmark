"""structure-free: phases found from set 1 scored on the weights of another set"""
import sys; sys.path.insert(0,'/home/user/ed/code'); from joint import *
P1=pickle.load(open('/home/user/ed/out/mine40.pkl','rb')); o,R=pickle.load(open('/home/user/ed/out/mine40_1024_sol.pkl','rb')); phi=dict(zip(P1['key'][o].tolist(),R[0][1][o]))
for n in sys.argv[1:]:
    P=pickle.load(open('/home/user/ed/out/%s.pkl'%n,'rb')); v=np.array([phi.get(int(k),np.nan) for k in P['key']]); m=~np.isnan(v[P['tri']]).any(1); W=P['W'][m]; th=(P['sgn'][m]*v[P['tri'][m]]).sum(1); sd=np.sqrt((abs(W)**2).sum()/2); print(n,m.sum(),'terms; set-1 phases score %.1f sd, mirror %.1f sd'%((W*np.exp(1j*th)).real.sum()/sd,(W*np.exp(-1j*th)).real.sum()/sd))

"""development, known phases: which predicted three-beam terms are actually seen in the residuals? weighted regression e ~ sum_k kappa_k m_k"""
from lik import *
h=sys.argv[1]; P=pickle.load(open('/home/user/ed/out/%s_ob.pkl'%h,'rb')); o=ordering(P,2000); J=Judge(P,o); B=P['OB']; f=np.zeros(P['nu']); f[o]=np.angle(J.T)
ins=np.zeros(P['nu'],bool); ins[o]=True; m=ins[B['fa']]&ins[B['fq']]&ins[B['fg']]; print('paths with known phases',m.mean().round(2))
z=B['C']*np.exp(1j*(B['sa']*f[B['fa']]+B['sq']*f[B['fq']]+B['sG']*f[B['fg']]+B['ph'])); z[~m]=0; w=B['w']; e=B['e']; n=len(e); jj=B['jj']
def reg(lab,name):
    K=lab.max()+1; M=np.zeros((n,K)); np.add.at(M,(jj,lab),z.real); A=(M*w[:,None]).T@M; b=(M*w[:,None]).T@e; k=np.linalg.solve(A+1e-9*np.eye(K),b); se=np.sqrt(np.diag(np.linalg.inv(A+1e-9*np.eye(K))))
    print(name,'kappa',k.round(2),'+-',se.round(2),flush=True)
aC=abs(B['C']); reg(np.zeros(len(z),int),'all')
q=np.quantile(aC[m],np.linspace(0,1,7)[1:-1]); reg(np.searchsorted(q,aC),'|C| sextiles')
reg(B['ci'][jj],'crystal')
mu=B['mu'][jj]; q=np.quantile(B['mu'],np.linspace(0,1,6)[1:-1]); reg(np.searchsorted(q,mu),'target intensity quintiles')
# path rank within its observation (strongest first)
r=np.zeros(len(z),int); 
for a,b_ in zip(np.r_[0,np.flatnonzero(np.diff(jj))+1],np.r_[np.flatnonzero(np.diff(jj))+1,len(jj)]): r[a:b_]=np.argsort(np.argsort(-aC[a:b_]))
reg(np.minimum(r//6,5),'rank in observation (6 per bin)')

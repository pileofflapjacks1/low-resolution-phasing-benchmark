"""development, known phases: complex kappa (does the model get the phase of each three-beam term right?)"""
from rew import *
h=sys.argv[1]; P=pickle.load(open('/home/user/ed/out/%s_ob.pkl'%h,'rb')); o=ordering(P,2000); J=Judge(P,o); B=P['OB']; f=np.zeros(P['nu']); f[o]=np.angle(J.T)
ins=np.zeros(P['nu'],bool); ins[o]=True; m=ins[B['fa']]&ins[B['fq']]&ins[B['fg']]
z=B['C']*np.exp(1j*(B['sa']*f[B['fa']]+B['sq']*f[B['fq']]+B['sG']*f[B['fg']]+B['ph'])); z[~m]=0; w=B['w']; e=B['e']; n=len(e); jj=B['jj']
def reg(lab,name):
    K=lab.max()+1; M=np.zeros((n,2*K)); np.add.at(M,(jj,lab),z.real); np.add.at(M,(jj,K+lab),-z.imag); A=(M*w[:,None]).T@M; k=np.linalg.solve(A+1e-9*np.eye(2*K),(M*w[:,None]).T@e); kc=k[:K]+1j*k[K:]
    print(name,'|kappa|',abs(kc).round(2),'angle deg',np.degrees(np.angle(kc)).round(0),flush=True)
reg(np.zeros(len(z),int),'all')
aC=abs(B['C']); q=np.quantile(aC[m],np.linspace(0,1,7)[1:-1]); reg(np.searchsorted(q,aC),'|C| sextiles')
reg(B['ci'][jj],'crystal')
ang=np.angle(B['C']); reg(((ang+np.pi)/(2*np.pi)*6).astype(int)%6,'by phase of C (6 bins)')

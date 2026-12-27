import sys; sys.path[:0]=['/home/user/pk/code']; from gate import *; from vec import Eng,energies
P=pickle.load(open('/home/user/ly/w4.pkl','rb')); dm=1/np.linalg.norm(P['Hu']@P['B'].T,axis=1).max(); phi,Fc,ok=truth(P,dm*.97,'/home/user/ly/ref/judge_r.pdb')
o=ordering(P,1024); E=Eng(P,o); z0=np.repeat(np.exp(1j*phi[o])[:,None],32,1); t=np.exp(1j*phi[o]); w=P['F'][o]*Fc[o]; F=P['F'][o]
print('self cc max',w.sum()/np.sqrt((F**2).sum()*(Fc[o]**2).sum()))
for q in (.05,.45,.6):
    x=E.quench(E.run(z0.copy(),np.full(150,q*E.loc),1),min(q,.3)*E.loc,2); e=energies(E,x); i=e.argmax()
    d=np.degrees(abs(np.angle(x[:,i]*t.conj()))); print(q,round(e[i],1),'cc %.2f err %.1f'%((w*(x[:,i]*t.conj()).real).sum()/np.sqrt((F**2).sum()*(Fc[o]**2).sum()),np.average(d,weights=F)),flush=True)

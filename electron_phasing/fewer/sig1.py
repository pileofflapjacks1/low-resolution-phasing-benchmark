"""relations containing one reflection family twice: how many, how strong, how often right (uses known phases)"""
import sys; sys.path.insert(0,'/home/user/ed/code'); from joint import *
for n in sys.argv[1:]:
    P=pickle.load(open('/home/user/ed/out/%s.pkl'%n,'rb')); t=P['tri'];s=P['sgn'];W=P['W']; F=np.angle(fc('/home/user/ed/ref/pdb9pis.ent',P['Hu'])); th=(s*F[t]).sum(1); v=(W*np.exp(1j*th)).real
    d=(t[:,0]==t[:,1])|(t[:,1]==t[:,2]); a=t[:,0]==t[:,1]; e=np.where(a,s[:,0]*s[:,1],s[:,1]*s[:,2]); 
    for nm,m in (('ordinary',~d),('one-phase (opposite)',d&(e<0)),('doubled',d&(e>0))): print(n,nm,m.sum(),'signal %.0f sd %.1f = %.1f sd'%(v[m].sum(),np.sqrt((abs(W[m])**2).sum()/2),v[m].sum()/np.sqrt((abs(W[m])**2).sum()/2)))
    m=d&(e<0); k=np.where(a,t[:,2],t[:,0])[m]; sk=np.where(a,s[:,2],s[:,0])[m]; w=np.where(sk>0,W[m],W[m].conj()); L=np.zeros(P['nu'],complex); np.add.at(L,k,w); i=np.where(L!=0)[0]; q=(L[i]*np.exp(1j*F[i])).real; print('  phases touched',len(i),'centric',P['cen'][i].sum(),'imag/real',abs(L[i].imag).sum()/abs(L[i].real).sum(),'sign right %.2f, weighted %.2f'%((q>0).mean(),q[q>0].sum()/abs(q).sum())); j=i[np.argsort(-abs(L[i]))][:20]; print('  strongest 20 right:',((L[j]*np.exp(1j*F[j])).real>0).sum(), abs(L[j]).round(1))

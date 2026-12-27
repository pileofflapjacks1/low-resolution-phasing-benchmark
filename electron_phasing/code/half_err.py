import sys; sys.path.insert(0,'/home/user/ed/code'); from joint import *
d,t=pickle.load(open('/home/user/ed/out/AB_auth.pkl','rb')); P=topack(d,t); o,R=pickle.load(open('/home/user/ed/out/AB_auth_1024_sol.pkl','rb')); phi=R[0][1]
for e in('pdb9pis.ent','pdb1ejg.ent'):
    T=fc('/home/user/ed/ref/'+e,P['Hu'][o]); X=P['F'][o]*np.exp(1j*phi[o]); c,s=cc(P['Hu'][o],X,T); z=np.exp(1j*phi[o])*T.conj()*np.exp(2j*np.pi*(P['Hu'][o]@np.array(s))); er=np.degrees(abs(np.angle(z))); w=P['F'][o]; d_=d['d'][o]; print(e,'cc %.3f'%c,'mean phase error %.1f, F-weighted %.1f, median %.1f'%(er.mean(),(er*w).sum()/w.sum(),np.median(er)),[('%.1f-%.1f'%(lo,hi),round(er[(d_>=lo)&(d_<hi)].mean(),1),int(((d_>=lo)&(d_<hi)).sum())) for lo,hi in((5,50),(3.5,5),(2.7,3.5),(2.3,2.7),(1.9,2.3))])
print('scores',[round(r[0]) for r in R])

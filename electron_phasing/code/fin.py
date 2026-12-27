import sys; sys.path.insert(0,'/home/user/ed/code'); from joint import *
for f in ('mine40','set2'):
    P=pickle.load(open('/home/user/ed/out/%s.pkl'%f,'rb')); o,R=pickle.load(open('/home/user/ed/out/%s_1024_sol.pkl'%f,'rb')); phi=R[0][1]
    for e in ('pdb9pis.ent','pdb1ejg.ent'):
        T=fc('/home/user/ed/ref/'+e,P['Hu'][o]); c,s=cc(P['Hu'][o],P['F'][o]*np.exp(1j*phi[o]),T); er=np.degrees(abs(np.angle(np.exp(1j*phi[o])*T.conj()*np.exp(2j*np.pi*(P['Hu'][o]@np.array(s)))))); print(f,e,'cc %.3f mean err %.1f median %.1f'%(c,er.mean(),np.median(er)),'solved starts in top 10:',sum(truecc(P,r[1],o)>.5 for r in R))

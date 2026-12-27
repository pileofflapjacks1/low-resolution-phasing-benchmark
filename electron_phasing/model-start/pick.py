"""can the three-beam terms pick the right placement when amplitudes can't? Rank many placements by fit and by Q of the model's own phases (figure-of-merit weighted)"""
from post import *
half,fn,lo,hi=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]); P=pickle.load(open('/home/user/ed/out/%s_ob.pkl'%half,'rb')); mod=read(fn,lo,hi); L=place(P,mod,nrot=5000,ntop=60,seed=1); o=ordering(P,1024); J=Judge(P,o); E=Eng(P,o); Es=Eng(scramble(P,5),o); r=[]
for l in L:
    f=phases(P,mod,*l[1:]); m=fom(prior(P,f)[0][o],P['cen'][o]); r.append((l[0],E.q(m[:,None])[0],Es.q(m[:,None])[0],mapcc(m,J),E.q(np.exp(1j*np.angle(f[o]))[:,None])[0]))
r=np.array(r); t=r[:,3].argmax(); print(half,fn,lo,hi,len(r),'placements; best true cc %.2f: rank by fit %d, by Q %d, by plain Q %d, by scrambled Q %d'%(r[t,3],(r[:,0]>r[t,0]).sum()+1,(r[:,1]>r[t,1]).sum()+1,(r[:,4]>r[t,4]).sum()+1,(r[:,2]>r[t,2]).sum()+1))
i=np.argsort(-r[:,1])[:4]; print('   top by Q (fit,Q,Qscr,cc,plainQ):',r[i].round(2).tolist())

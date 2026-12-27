import pickle,time,sys; from fast import *
D=pickle.load(open('/home/user/ed/sim/sim.pkl','rb'));N=np.abs(D['H']).max(0); tab=np.zeros(2*N+1,complex); tab[tuple((D['H']+N).T)]=D['F']
P=pickle.load(open(sys.argv[1],'rb')); Ft=tab[tuple((P['Hu']+N).T)]; nref,starts,sw,Tm=int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),float(sys.argv[5])
t=time.time(); s,R=go(P,nref,starts,sw,procs=2,Tm=Tm); print(sys.argv[1][-14:],nref,sw,Tm,'Qtrue',round(score(P,np.angle(Ft),s)),[(round(q),round(cc(P['Hu'][s],P['F'][s]*np.exp(1j*p[s]),Ft[s])[0],2)) for q,p in R[:8]],round(time.time()-t),flush=True)

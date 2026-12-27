import pickle,time,sys; from fast import *
D=pickle.load(open('/home/user/ed/sim/sim.pkl','rb'));N=np.abs(D['H']).max(0); tab=np.zeros(2*N+1,complex); tab[tuple((D['H']+N).T)]=D['F']
P=pickle.load(open(sys.argv[1],'rb')); Ft=tab[tuple((P['Hu']+N).T)]; nref=int(sys.argv[2]); o,arr=compact(P,nref); W=np.abs(arr[-1]);ptr=arr[0]; loc=np.median([W[ptr[i]:ptr[i+1]].max() for i in range(nref//4)])
for hi,lo,n in [(1.3,.7,1500),(1.05,.9,1500),(.9,.6,1500)]:
    t=time.time(); s,R=go(P,nref,12,0,seed=50,procs=3,Tl=loc*np.r_[np.linspace(hi,lo,n),np.linspace(lo,.02,100)]); print(hi,lo,n,'Qtrue',round(score(P,np.angle(Ft),s)),[(round(q),round(float(cc(P['Hu'][s],P['F'][s]*np.exp(1j*p[s]),Ft[s])[0]),2)) for q,p in R[:5]],round(time.time()-t),flush=True)

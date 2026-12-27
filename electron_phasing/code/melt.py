import pickle,sys; from fast import *
D=pickle.load(open('/home/user/ed/sim/sim.pkl','rb'));N=np.abs(D['H']).max(0); tab=np.zeros(2*N+1,complex); tab[tuple((D['H']+N).T)]=D['F']
P=pickle.load(open(sys.argv[1],'rb')); Ft=tab[tuple((P['Hu']+N).T)]; nref=int(sys.argv[2]); o,arr=compact(P,nref); W=np.abs(arr[-1]);ptr=arr[0]; loc=np.median([W[ptr[i]:ptr[i+1]].max() for i in range(nref//4)]); z=Ft[o]/abs(Ft[o]); print('loc',loc)
nz=np.array([np.sqrt((W[ptr[i]:ptr[i+1]]**2).sum()) for i in range(nref)]); print('rms local field',np.percentile(nz,[5,50,95]))
def E(z): p=np.zeros(P['nu']);p[o]=np.angle(z); return score(P,p,o)
for f in (.3,.6,1,1.5,2,3,4,6): 
    T=np.full(150,f*loc); a=heat(nref,P['cen'][o],*arr,T,z.astype(complex),1); b=heat(nref,P['cen'][o],*arr,T,np.zeros(0,complex),2); print(f,'from truth Q',round(E(a)),'overlap',round((a*z.conj()).real.mean(),2),'| random Q',round(E(b)))

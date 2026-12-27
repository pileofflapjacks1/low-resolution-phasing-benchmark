import pickle,time; from mr import *; from vec import *
P=pickle.load(open('/home/user/ed/out/A_ob.pkl','rb')); o=ordering(P,1024); J=Judge(P,o)
for n in sys.argv[1:]:
    fn,lo,hi=n.split(':'); mod=read(fn,int(lo),int(hi)); t=time.time(); L=place(P,mod); print(n,len(mod[0]),'atoms',round(time.time()-t),'s','amplitude cc',[round(l[0],3) for l in L[:6]])
    for l in L[:3]: f=phases(P,mod,*l[1:]); print('   map cc with known',J(np.exp(1j*np.angle(f[o]))[:,None]).round(2),'mirror',J(np.exp(-1j*np.angle(f[o]))[:,None]).round(2),flush=True)

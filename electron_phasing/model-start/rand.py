from t2 import *
P=pickle.load(open('/home/user/ed/out/T%s_ob.pkl'%sys.argv[1],'rb')); s=int(sys.argv[2]); o=ordering(P,1024); J=Judge(P,o); E=Eng(P,o); sw=3000
z=E.quench(E.run(E.rand(s),np.linspace(.9,.6,sw)*E.loc,s),.6*E.loc,s+1); e=energies(E,z); c=J(z); i=np.argsort(-e)[:3]; t=E.quench(np.repeat(np.exp(1j*np.angle(J.T))[:,None],32,1),.3*E.loc,9); print('random starts',sys.argv[1:],'top Q',e[i].round(),'cc',c[i].round(2),'median Q %.0f best cc %.2f'%(np.median(e),c.max()),'| from true phases Q %.0f'%energies(E,t).max(),flush=True)

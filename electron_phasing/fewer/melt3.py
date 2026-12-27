from vec import *
h=sys.argv[1]; P,o=data(h,1024); E=Eng(P,o); J=Judge(P,o); z0=np.repeat(np.exp(1j*np.angle(J.T))[:,None],32,1)
for T in map(float,sys.argv[2].split(',')):
    z=E.run(z0,np.full(int(sys.argv[3]),T*E.loc),5); c=J(z); r=E.run(E.rand(1),np.full(int(sys.argv[3]),T*E.loc),6); print(h,'T/loc',T,'from truth: cc median %.2f min %.2f, energy %.0f | from random energy %.0f'%(np.median(c),c.min(),energies(E,z).mean(),energies(E,r).mean()),flush=True)

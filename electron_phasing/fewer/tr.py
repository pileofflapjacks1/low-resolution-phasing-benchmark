from vec import *
h=sys.argv[1]
for n in map(int,sys.argv[2:]):
    P,o=data(h,n); E=Eng(P,o); J=Judge(P,o); z=np.repeat(np.exp(1j*np.angle(J.T))[:,None],32,1); z=E.quench(E.run(z,np.full(100,.3*E.loc),1),.3*E.loc,2); e=energies(E,z); print(h,n,'relaxed truth %.0f cc %.2f'%(e.max(),J(z)[e.argmax()]),'terms',len(E.a[1])//3,flush=True)

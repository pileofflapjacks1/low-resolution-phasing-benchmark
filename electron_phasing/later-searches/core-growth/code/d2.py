"""phase-free temperature scale: energy of random starts held at T (cooling), against T/loc. with known phases: melting of the right answer"""
import sys; sys.path[:0]=['/home/user/cg','/home/user/sp','/home/user/pk/code']; from beamg import *
fn,ref=sys.argv[1:3]; P=load(fn,False); o=order2(P)[0]
if ref=='crambin':
    from truth import fc; F=fc('/home/user/ed/ref/pdb9pis.ent',P['Hu'])
else: dm=1/np.linalg.norm(P['Hu']@P['B'].T,axis=1).max(); phi,_,ok=truth(P,dm*.97,ref); F=np.exp(1j*phi)
Ts=[1.5,1.2,1.,.8,.65,.5,.4,.3,.2,.12,.07]
for n in (180,513,1024):
    E=Eng(P,o[:n]); J=J3(P,o[:n],ref); ph=np.repeat(np.exp(1j*np.angle(F[o[:n]]))[:,None],32,1)
    z=E.rand(1);en=[]
    for T in Ts: z=E.run(z,np.full(120,T)*E.loc,1); en.append(energies(E,z).mean())
    q=energies(E,E.quench(z,.07*E.loc,2)).mean(); y=ph;cr=[]
    for T in Ts[::-1]: y=E.run(y,np.full(120,T)*E.loc,3); cr.append((energies(E,y).mean()/q,np.mean([J.one(y[:,i]) for i in range(0,32,4)])))
    print(fn[-10:],n,'loc %.2f q %.0f'%(E.loc,q)); print('  T/loc ',*['%5.2f'%t for t in Ts]); print('  random',*['%5.2f'%(e/q) for e in en]); print('  right ',*['%5.2f'%c[0] for c in cr[::-1]]); print('  cc    ',*['%5.2f'%c[1] for c in cr[::-1]],flush=True)

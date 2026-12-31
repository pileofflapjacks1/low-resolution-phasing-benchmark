"""which way of picking reflections makes the right answer stand out earliest? diagnostic, known phases"""
import sys; sys.path[:0]=['/home/user/cg','/home/user/sp','/home/user/pk/code']; from beam4 import *
fn,ref=sys.argv[1:3]; P=load(fn,False)
if ref=='crambin':
    from truth import fc; F=fc('/home/user/ed/ref/pdb9pis.ent',P['Hu'])
else: dm=1/np.linalg.norm(P['Hu']@P['B'].T,axis=1).max(); phi,_,ok=truth(P,dm*.97,ref); F=np.exp(1j*phi)
Q=dict(P); V={}
V['pw']=order2(P)[0]; Q['pw']=P['pw']**.5; V['pw^.5']=order2(Q)[0]; Q['pw']=P['pw']**2; V['pw^2']=order2(Q)[0]; Q['pw']=np.abs(P['W']); V['|W|']=order2(Q)[0]; V['at 512']=order2(P,at=512)[0]; V['peel']=ordering(P,1024)
for k,o in V.items():
    s=f'{fn[-10:]} {k:7s}'
    for n in (107,180,304,395,513,666,1024):
        E=Eng(P,o[:n]); h=lambda r: r*E.loc
        q=np.concatenate([energies(E,E.quench(E.run(E.rand(3+i),np.linspace(1.2,.07,300)*E.loc,3+i),.07*E.loc,4)) for i in range(2)]); tr=np.repeat(np.exp(1j*np.angle(F[o[:n]]))[:,None],32,1); r=np.median(energies(E,E.quench(E.run(tr,np.full(100,.1*E.loc),1),.07*E.loc,2))); s+=' %d:%+.1f'%(n,(r-q.mean())/q.std())
    print(s,flush=True)

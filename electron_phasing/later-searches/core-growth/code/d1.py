"""where are right candidates lost? grow from right cores at several holding temperatures; compare orderings"""
import sys; sys.path[:0]=['/home/user/cg','/home/user/sp','/home/user/pk/code']; from beamg import *; import beamg
fn,od,mode=sys.argv[1],sys.argv[2],sys.argv[3]; P=load(fn,False); from vec import Judge; o=order2(P)[0] if od=='greedy' else ordering(P,1024); t=time.time()
from truth import fc
F=fc('/home/user/ed/ref/pdb9pis.ent',P['Hu']); phi=np.angle(F)
def ev(n,z): return np.array([J3(P,o[:n],'crambin').one(z[:,i]) for i in range(0,32,2)])
if mode=='sizes':
    for n in (64,107,180,304,513,1024):
        E=Eng(P,o[:n]); tr=np.repeat(np.exp(1j*phi[o[:n]])[:,None],32,1); x=E.quench(E.run(tr,np.full(150,.3*E.loc),1),.3*E.loc,2); z=E.quench(E.run(E.rand(3),np.linspace(1.5,.3,1500)*E.loc,3),.3*E.loc,4); print(fn,od,n,'links',len(E.a[1])//3,'loc %.1f'%E.loc,'exact %.0f relaxed %.0f cc %.2f | random starts best %.0f median %.0f'%(energies(E,tr)[0],np.median(energies(E,x)),np.median(ev(n,x)),energies(E,z).max(),np.median(energies(E,z))),flush=True)
else:
    L=[64]
    while L[-1]<1024: L.append(min(1024,int(L[-1]*1.3)))
    S={m:Eng(P,o[:m]) for m in L}
    for Th in map(float,sys.argv[4].split(',')):
        for n0 in (180,304,513):
            z=np.repeat(np.exp(1j*phi[o[:n0]])[:,None],32,1); s=f'{fn} {od} hold {Th} from {n0}:'; n=n0
            z=S[n0].run(z,np.linspace(Th,.3,40)*S[n0].loc,5)
            for m in [x for x in L if x>n0]:
                E=S[m]; y=E.rand(7+m); y[:n]=z; f=E.cen; E.cen=np.where(np.arange(m)<n,2,f).astype(np.uint8); y=fsweep(E,y,np.linspace(max(1.5*Th/.8,.4),.3,50)*E.loc,np.zeros((m,R_)),m); E.cen=f; y=E.run(y,np.linspace(Th,min(.3,Th),40)*E.loc,m+1); z=y;n=m; c=ev(m,z); s+=f' {m}:{np.median(c):.2f}({(c>=.5).sum()}/16)'
            print(s,'score %.0f'%np.median(energies(S[1024],z)),flush=True)

"""judgeQ.py weights n : compare saved winners with placedS.pdb; score from true phases"""
import sys; sys.path[:0]=['/home/user/pk/code']; from search2 import *; os.chdir('/home/user/ly')
fn,n=sys.argv[1],int(sys.argv[2]); P0=pickle.load(open(fn,'rb')); phi,Fc,ok=truth(P0,2.9,'/home/user/ly/placedS.pdb')
for scr in (0,1):
    P=scramble(P0,5) if scr else P0; Z=np.load(fn[:-4]+('_scr' if scr else '')+'_n%d_s2.npz'%n); o=Z['o']; C=Cor(P,o,phi,Fc); X=Z['X']; print(fn,n,'scrambled' if scr else 'measured','cc of top 8',[round(float(C.one(X[:,k])),2) for k in range(8)],'other hand %.2f'%C.one(X[:,0].conj()),'phase error %.0f'%C.err(X[:,0]),'best %.0f median %.0f'%(Z['e'][0],Z['med']))
    if not scr: E=Eng(P,o); x=E.quench(E.run(np.repeat(np.exp(1j*phi[o])[:,None],32,1),np.full(150,.3*E.loc),1),.3*E.loc,2); e=energies(E,x); i=e.argmax(); print('  from true phases: score %.0f cc %.2f (max possible %.2f)'%(e[i],C.one(x[:,i]),C.one(C.t)))

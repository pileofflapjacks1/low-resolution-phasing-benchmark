"""opens the known structure, after the answers are saved"""
import sys; sys.path[:0]=['/home/user/cg','/home/user/sp','/home/user/pk/code']; from beam5 import *
for tag,fn,ans in (('3000','/home/user/ly/Q3.pkl','/home/user/cg/lys_real.npz'),('1400','/home/user/ly/Q.pkl',None)):
    P=load(fn,False); o=ordering(P,1024); ref='/home/user/ly/placedS.pdb'; J=J3(P,o,ref); phi,_,ok=truth(P,2.9,ref)
    if ans:
        A=np.load(ans); assert (A['o']==o).all(); Z=A['Z']; c=[J.one(Z[:,i]) for i in range(64)]; print('top answer cc %.2f, other hand %.2f, phase error %.0f'%(c[0],J.one(Z[:,0].conj()),J.err(Z[:,0])),'| best cc among 64 best %.2f'%max(c))
    E=Eng(P,o); h=cal(E); tr=np.repeat(np.exp(1j*phi[o])[:,None],32,1); hi,lo=h(.4),h(.95)
    f=np.concatenate([energies(E,E.quench(E.run(E.rand(900+i),np.linspace(hi,lo,1500),900+i),lo,1)) for i in range(4)]); print(tag,'families: false median %.0f sd %.1f best of 128 %.0f'%(np.median(f),f.std(),f.max()),flush=True)
    for fr in (.95,.9,.85,.8,.7):
        x=E.quench(E.run(tr,np.linspace(h(fr),lo,300),1),lo,2); e=energies(E,x); k=e.argmax(); print('  right phases held at %.2f: score best %.0f median %.0f, lead over false median %.1f sd, cc %.2f'%(fr,e[k],np.median(e),(np.median(e)-np.median(f))/f.std(),J.one(x[:,k])),flush=True)

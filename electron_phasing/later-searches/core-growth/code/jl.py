"""opens the known structure, after the answers are saved"""
import sys; sys.path[:0]=['/home/user/cg','/home/user/sp','/home/user/pk/code']; from beam5 import *
P0=load('/home/user/ly/Q3.pkl',False)
for k in ('real','scr'):
    f=f'/home/user/cg/ans_Q3_{k}_peel_1_b5.npz'
    if not os.path.exists(f): continue
    A=np.load(f); P=scramble(P0,5) if k=='scr' else P0; o=A['o'][:1024]; J=J3(P,o,'/home/user/ly/placedS.pdb'); Z=A['Z']; ag=[J.agree(Z[:,0],Z[:,i]) for i in range(16)]
    print(k,'top answer: map correlation %.2f, other hand %.2f, phase error %.0f'%(J.one(Z[:,0]),J.one(Z[:,0].conj()),J.err(Z[:,0])),'| next 15',[round(float(J.one(Z[:,i])),2) for i in range(1,16)],'| agree with top',np.round(ag,2),'score',A['e'][:3])
    if k=='real':
        phi,_,ok=truth(P,2.9,'/home/user/ly/placedS.pdb'); E=Eng(P,o); x=E.quench(E.run(np.repeat(np.exp(1j*phi[o])[:,None],32,1),np.full(150,.2*E.loc),1),.07*E.loc,2); e=energies(E,x); print('from known phases: score %.0f, cc %.2f'%(e.max(),J.one(x[:,e.argmax()])))

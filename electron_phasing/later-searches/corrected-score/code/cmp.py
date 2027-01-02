"""cmp.py weights model.pdb SG answer.npz : compares a SAVED answer with the known structure"""
import sys; ans=sys.argv[4]; src=open('/home/user/cg/msig.py').read().split('E=Eng(P,o)')[0]; exec(src)
d=np.load(ans); z=d['Z']; assert (d['o']==o).all(); w=mu*Fo*abs(F)
def perr(p): return min((w*np.degrees(np.arccos(np.clip((p*np.exp(-1j*phi)).real*s,-1,1)))).sum()/w.sum() for s in sh)
print(ans.split('/')[-1],'recognised' if d['rec'] else 'not recognised','| starts',len(d['es']),'| winner score %.0f map cc %.3f phase error %.1f deg'%(d['e'][0],cct(z[:,0]),perr(z[:,0])),'| ceiling with right phases %.3f'%cct(np.exp(1j*phi)),'| mirror image %.3f'%cct(z[:,0].conj()),'| next seven',np.round([cct(z[:,i]) for i in range(1,8)],2),'| starts right in best 64:',sum(cct(z[:,i])>.5 for i in range(64)))

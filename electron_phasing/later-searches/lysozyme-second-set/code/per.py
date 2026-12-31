"""per crystal strength with known phases, all measured spots of the chosen families"""
import sys; sys.path[:0]=['/home/user/pk/code']; from gate import *; os.chdir('/home/user/ly')
for f in sys.argv[1:]:
    P=pickle.load(open(f,'rb')); phi,Fc,ok=truth(P,2.9,'/home/user/ly/placedS.pdb'); O=P['OB']; jj=O['jj']
    t=O['sa']*phi[O['fa']]+O['sq']*phi[O['fq']]+O['sG']*phi[O['fg']]+O['ph']; m=ok[O['fa']]&ok[O['fq']]&ok[O['fg']]; pr=np.bincount(jj[m],(O['C']*np.exp(1j*t)).real[m],len(O['g'])); d=O['g']*pr; ci=O['ci'].astype(int)
    print(f,'all %.1f'%(d.sum()/np.sqrt((d**2).sum())),[(P['runs'][i],'z %.1f'%(d[ci==i].sum()/np.sqrt((d[ci==i]**2).sum())),'n',int((ci==i).sum()),'per root spot %.3f'%(d[ci==i].sum()/np.sqrt((d[ci==i]**2).sum())/np.sqrt((ci==i).sum())),'R %.2f'%(abs(O['e'][ci==i]).sum()/O['mu'][ci==i].sum())) for i in range(ci.max()+1)])

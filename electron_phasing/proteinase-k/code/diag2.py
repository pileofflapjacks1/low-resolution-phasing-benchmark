import sys; sys.path[:0]=['/home/user/pk/code']; from gate import *; from rew import rebuild
P=pickle.load(open('p2.pkl','rb')); phi,Fc,ok=truth(P,2.91); o=ordering(P,1024); g=P['good']&ok&(Fc>0); q=np.linalg.norm(P['Hu']@P['B'].T,axis=1)
print('amplitude cc by resolution',[(round(1/b,1),round(float(np.corrcoef(P['F'][k],Fc[k])[0,1]),2)) for a,b in ((.02,.12),(.12,.18),(.18,.24),(.24,.29),(.29,.334)) for k in [g&(q>a)&(q<=b)]])
B=P['OB']; cr=B['ci'][B['jj']]
print('per crystal z',[(P['runs'][k],round(float(zs(rebuild(P,(cr==k)*1.),phi,o)[0]),1)) for k in range(len(P['runs']))])
# size of effect: regression of residual on predicted modulation with true phases
z=B['C']*np.exp(1j*(B['sa']*phi[B['fa']]+B['sq']*phi[B['fq']]+B['sG']*phi[B['fg']]+B['ph'])); m=np.bincount(B['jj'],z.real,len(B['e'])); w=B['w']; print('strength (1 = theory) per crystal',[round(float((w*B['e']*m)[B['ci']==k].sum()/(w*m*m)[B['ci']==k].sum()),3) for k in range(len(P['runs']))]); print('predicted modulation / expected noise %.2f; residual rms / mu %.2f'%(np.sqrt((w*m*m).mean()),np.sqrt((B['e']**2).mean())/B['mu'].mean()))
from vec import Judge
A=pickle.load(open('/home/user/ed/out/A_ob.pkl','rb')); oa=ordering(A,1024); J=Judge(A,np.arange(A['nu'])); pa=np.angle(J.T); k=A['good']; print('crambin, 20 crystals: amplitude cc %.2f, true z %.1f'%(np.corrcoef(A['F'][k],abs(J.T)[k])[0,1],zs(A,pa,oa)[0]))
B=A['OB']; z=B['C']*np.exp(1j*(B['sa']*pa[B['fa']]+B['sq']*pa[B['fq']]+B['sG']*pa[B['fg']]+B['ph'])); m=np.bincount(B['jj'],z.real,len(B['e'])); w=B['w']; print('crambin strength %.3f; predicted modulation / noise %.2f; residual rms / mu %.2f; triplet obs %d'%((w*B['e']*m).sum()/(w*m*m).sum(),np.sqrt((w*m*m).mean()),np.sqrt((B['e']**2).mean())/B['mu'].mean(),len(B['e'])))

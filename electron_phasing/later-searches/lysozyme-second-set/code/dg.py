import sys; sys.path[:0]=['/home/user/pk/code']; from gate import *; os.chdir('/home/user/ly'); from feas import ops,sym
P=pickle.load(open('w3.pkl','rb')); phi,Fc,ok=truth(P,2.9,'/home/user/feas/9orz.ent'); F=P['F']; q=np.linalg.norm(P['Hu']@P['B'].T,axis=1); k=ok&P['good']
for a,b in ((0,.1),(.1,.15),(.15,.2),(.2,.25),(.25,.3),(.3,.34)): m=k&(q>=a)&(q<b); print('q %.2f-%.2f'%(a,b),m.sum(),'cc F %.2f'%np.corrcoef(F[m],Fc[m])[0,1])
o=np.argsort(-F*k)[:12]; print('strong observed',[(tuple(int(v) for v in P['Hu'][i]),int(F[i]),int(Fc[i])) for i in o]); o=np.argsort(-Fc*k)[:12]; print('strong known',[(tuple(int(v) for v in P['Hu'][i]),int(F[i]),int(Fc[i])) for i in o])
P0=pickle.load(open('/home/user/pk/qB.pkl','rb')); ph,Fk,ok0=truth(P0,2.9); kk=ok0&P0['good']; print('proteinase K for comparison %.2f'%np.corrcoef(P0['F'][kk],Fk[kk])[0,1])
# systematic absences (no structure needed)
X=pickle.load(open('L2.pkl','rb')); H=np.concatenate([x['h'] for x in X]); Z=np.concatenate([x['I']/np.sqrt(x['V']) for x in X])
A=np.abs(H); m=(A[:,1:]==0).all(1)|((A[:,0]==0)&(A[:,2]==0)); g=A[m].max(1); print('h00',[(int(n),round(float(Z[m][g==n].mean()),1),int((g==n).sum())) for n in np.unique(g) if n<22]); m=(A[:,:2]==0).all(1); g=A[m,2]; print('00l',[(int(n),round(float(Z[m][g==n].mean()),1),int((g==n).sum())) for n in np.unique(g)])

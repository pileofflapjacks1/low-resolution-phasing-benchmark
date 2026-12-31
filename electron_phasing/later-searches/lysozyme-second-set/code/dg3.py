import sys; sys.path[:0]=['/home/user/pk/code']; from gate import *; os.chdir('/home/user/ly'); from feas import Crystal,ops,sym
z=Crystal('193l.ent','P43212',2.9,200); O=ops('P43212'); kz=sym(z.Hu,O)[1]; o=np.argsort(kz); kz=kz[o]; Fz=abs(z.F)[o]
b0=np.array([.08,.12,.16,.2,.24,.28,.32])
def nrm(q,y):
    b=np.digitize(q,b0); s=np.array([max(y[b==i].mean(),1e-9) if (b==i).any() else 1 for i in range(8)]); return np.sqrt(np.clip(y/s[b],0,None))
qz=np.linalg.norm(z.Hu@z.B.T,axis=1)[o] if hasattr(z,'B') else None
P=pickle.load(open('w3.pkl','rb')); phi,Fc,ok=truth(P,2.9,'193l.ent'); k=ok&P['good']; q=np.linalg.norm(P['Hu']@P['B'].T,axis=1); a=nrm(q[k],P['F'][k]**2);c=nrm(q[k],Fc[k]**2); L=abs(P['Hu'][k][:,2])
print('merged normalized cc %.2f'%np.corrcoef(a,c)[0,1],'by l',[(l,int((L==l).sum()),round(float(np.corrcoef(a[L==l],c[L==l])[0,1]),2)) for l in range(11) if (L==l).sum()>20])
print('by q',[(round(float(x),2),round(float(np.corrcoef(a[(q[k]>=x)&(q[k]<x+.04)],c[(q[k]>=x)&(q[k]<x+.04)])[0,1]),2)) for x in np.arange(.04,.33,.04)])
D=dict(zip(sym(P['Hu'],O)[1][k],c)); out=[]
for x in pickle.load(open('L2.pkl','rb')):
    kk=sym(x['h'],O)[1]; y=nrm(x['q'],x['I']*abs(x['D'])); g=np.array([D.get(t,np.nan) for t in kk]); m=np.isfinite(g)&(x['q']<.33)
    u,i=np.unique(kk[m],return_inverse=True); n=np.bincount(i); Y=np.bincount(i,y[m])/n; G=np.bincount(i,g[m])/n; out.append((round(float(np.corrcoef(Y,G)[0,1]),2),x['run']))
print(sorted(out,reverse=True))

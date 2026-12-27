import sys; sys.path[:0]=['/home/user/pk/code']; from gate import *; from feas import ops,sym
X=pickle.load(open('x1.pkl','rb')); z=Crystal('/home/user/feas/7skx.ent','P43212',2.4,200); K={int(k):i for i,k in enumerate(np.unique(sym(z.Hu,z.O)[1]))}
key=sym(z.Hu,z.O)[1]; K=dict(zip(key.tolist(),abs(z.F)))
def norm(J,q): b=np.digitize(q,[.1,.15,.2,.25,.3,.35]); e=np.zeros(len(J)); [e.__setitem__(b==i,J[b==i]/J[b==i].mean()) for i in np.unique(b)]; return np.sqrt(np.clip(e,0,None))
for x in X:
    m=(x['q']<.4); h=x['h'][m]; q=x['q'][m]; e=norm(x['I'][m]*abs(x['D'][m]),q); D=abs(x['D'][m]); fr=x['frame'][m]; k=sym(h,z.O)[1]; f=np.array([K.get(int(i),0) for i in k]); ok=f>0
    print(x['run'],'cc with known by |D|',[round(float(np.corrcoef(e[s],norm(f**2,q)[s])[0,1]),2) for a,b in ((.015,.05),(.05,.1),(.1,.2),(.2,.4)) for s in [ok&(D>a)&(D<=b)]],'by frame',[round(float(np.corrcoef(e[s],norm(f**2,q)[s])[0,1]),2) for s in np.array_split(np.argsort(fr),6)],end=' ')
    T=dict(zip(map(tuple,h),e)); out=[]
    for R,t in z.O:
        for sg in (1,-1):
            a=[(v,T[g]) for v,g in zip(e,map(tuple,sg*(h@R))) if g in T]; out.append(round(float(np.corrcoef(np.array(a).T)[0,1]),2) if len(a)>200 else None)
    print('mates by operator',out[1:],'repeat measurements',len(h)-len(T))
    ref=[('hkl',np.eye(3,dtype=int)),('swap a c',np.array([[0,0,1],[0,1,0],[1,0,0]]))]
    b=x['I'][m]/np.sqrt(x['V'][m]); s=ok&(b>5); print('   strong spots only cc',round(float(np.corrcoef(e[s],norm(f**2,q)[s])[0,1]),2),s.sum())
    Rw=np.linalg.inv(np.eye(3)); 

import sys,time; import rotn; from rotn import *; from forms import raw,model
def run(names,out,dmin=2.5,rout=15,T=None):
    t0=time.time(); rw=[raw(p)[:5] for p in names]; rs=np.arange(4.5,rout,min(1.,dmin/3)); lmax=min(60,int(2*np.pi*rout/dmin)//2*2); nf=len(names)
    A=[coefs(c,g,H,d,I,dmin,rs,lmax) for c,g,H,d,I in rw]; P={(i,j):Pair(A[i],A[j],rs,lmax).grid(72) for i in range(nf) for j in range(i+1,nf)}; S=[symm(q[0],q[1]) for q in rw]
    o=joint(P,S,nf); rv=np.array([q[1] for q in o]); st,sc=refine(o[0][0],P,nf); np.savez(out,**{n:st[i] for i,n in enumerate(names)}); print('top %.1f next %.1f contrast %.1f'%(rv[0],rv[1],(rv[0]-rv[1])/rv[1:].std()),'%.0fs'%(time.time()-t0))
    if T is not None:
        E=np.array([[err(st[i]@st[j].T,T[i]@T[j].T,S[i],S[j]) if i!=j else 0 for j in range(nf)] for i in range(nf)]); print('pair error mean %.1f max %.1f'%(E[np.triu_indices(nf,1)].mean(),E.max()),dict(zip(names,E.sum(1).round()/ (nf-1))))
if __name__=='__main__':
    names=sys.argv[2].split(','); from forms import load; import io,contextlib
    with contextlib.redirect_stdout(io.StringIO()): fs,_=load(names,sys.argv[3])
    run(names,sys.argv[1],T=[f['R'] for f in fs])

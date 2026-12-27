from vec import *; from phase import sym_p21
def expand(Hu):
    Es=[Hu,Hu*[-1,1,-1],-Hu,-Hu*[-1,1,-1]]; out=[]
    for E in Es: _,_,s,d=sym_p21(E); out.append((E,s,d))
    return out
class Map:
    def __init__(s,H,F,g=(48,24,28)):
        s.ex=expand(H); s.F=F; s.g=g; s.H=np.vstack([e[0] for e in s.ex]); s.idx=tuple((s.H%np.array(g)).T)
    def rho(s,phi):
        A=np.zeros(s.g,complex); v=np.concatenate([s.F*np.exp(1j*(sg*phi+2*np.pi*d)) for E,sg,d in s.ex])
        # dedupe: each reciprocal point once
        _,u=np.unique(s.H,axis=0,return_index=True); np.add.at(A,tuple(a[u] for a in s.idx),v[u]); return np.fft.ifftn(A).real*A.size
def stats(r):
    r=(r-r.mean())/r.std(); f=np.sort(r.ravel()); return dict(skew=round(float((r**3).mean()),3),kurt=round(float((r**4).mean()),2),neg=round(float((r<-1.5).mean()),4))
if __name__=='__main__':
    h=sys.argv[1]; P,o=data(h,1024); E=Eng(P,o); J=Judge(P,o); M=Map(P['Hu'][o],P['F'][o])
    tf=np.angle(J.T); rt=M.rho(tf); # check against direct structure factors on all equivalents
    Fd=fc('/home/user/ed/ref/pdb9pis.ent',M.H); A=np.zeros(M.g,complex); _,u=np.unique(M.H,axis=0,return_index=True); np.add.at(A,tuple(a[u] for a in M.idx),(np.tile(P['F'][o],4)*np.exp(1j*np.angle(Fd)))[u]); rd=np.fft.ifftn(A).real
    print('expansion check cc',np.corrcoef(rt.ravel(),rd.ravel())[0,1].round(4), 'imag frac',abs(np.fft.ifftn(A).imag).max()/abs(rd).max())
    print('truth',stats(rt),'mirror',stats(M.rho(-tf)))
    z=np.repeat(np.exp(1j*tf)[:,None],32,1); z=E.quench(E.run(z,np.full(100,.3*E.loc),1),.3*E.loc,2); e=energies(E,z); print('relaxed truth',round(e.max()),stats(M.rho(np.angle(z[:,e.argmax()]))), 'cc',J(z)[e.argmax()].round(2))
    for s in range(2):
        z=dwell(E,.4,1500,s); e=energies(E,z); c=J(z); 
        for r in np.argsort(-e)[:6]: print('wrong %.0f cc %.2f'%(e[r],c[r]),stats(M.rho(np.angle(z[:,r]))))
    r=np.random.default_rng(0); print('random phases',stats(M.rho(r.random(1024)*2*np.pi)))

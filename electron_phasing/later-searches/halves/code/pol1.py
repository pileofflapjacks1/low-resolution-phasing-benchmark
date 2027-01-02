"""pol.py : both pkB1 answers: agreement over origins, and a longer cooling from each answer and its runners-up (no structure read)"""
from lsq import *; W='/home/user/sc/w/'; P,o,E,S=load(W+'pkB1_a.pkl',W+'pkB1F.pkl'); h=cal(E); lo=h(.95); H=P['Hu'][o]; w=P['F'][o]**2; w/=w.sum(); sh=[np.cos(np.pi*(H@np.array(v))).round() for v in ((0,0,0),(1,1,0),(0,0,1),(1,1,1))]; ag=lambda a,b:max((w*s*(a.conj()*b).real).sum() for s in sh)
A=[np.load(W+'A_pkB1_%d.npz'%s) for s in (91,92)]; print('answers agree %.2f'%ag(A[0]['Z'][:,0],A[1]['Z'][:,0])); B=[]
def f(a): d=A[a]; z=np.repeat(d['Z'][:,:1],16,1).astype(complex); z,L,V=S.anneal(z,np.r_[np.linspace(1.8*lo,lo,2000),np.linspace(lo,.03*lo,150)],.3,.5,5+a); g=G(L,V); i=g.argmax(); return z[:,i],g
with get_context('fork').Pool(2) as p: B=p.map(f,[0,1])
for a in (0,1): print('seed',(91,92)[a],'start G %.0f'%A[a]['e'][0],'after polish best %.0f median %.0f'%(B[a][1].max(),np.median(B[a][1]))); np.savez(W+'pol1_%d.npz'%(91+a),e=np.array([B[a][1].max()]),Z=np.repeat(B[a][0][:,None],64,1),o=o,es=np.zeros(1),rec=True)
print('polished answers agree %.2f'%ag(B[0][0],B[1][0]))

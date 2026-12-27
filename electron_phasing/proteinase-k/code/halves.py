"""agreement of two independently solved halves, no known structure: best over origins (and hand, reported apart)"""
import sys; A=sys.argv[1:]; sys.argv=['x']; sys.path[:0]=['/home/user/pk/code']; from search import *
P,Q=[pickle.load(open(f,'rb')) for f in A[:2]]; a,b=[np.load(f) for f in A[2:4]]
ka={tuple(P['Hu'][i]):n for n,i in enumerate(a['o'])}; ix=[(ka[tuple(Q['Hu'][i])],n) for n,i in enumerate(b['o']) if tuple(Q['Hu'][i]) in ka]; i,j=np.array(ix).T
H=P['Hu'][a['o'][i]]; F=np.sqrt(P['F'][a['o'][i]]*Q['F'][b['o'][j]]); mu=mult(P)[a['o'][i]]; sh=[np.cos(2*np.pi*(H@np.array(v))).round() for v in ((0,0,0),(.5,.5,0),(0,0,.5),(.5,.5,.5))]; w=mu*F*F
def cc(x,y): return max((w*(x*y.conj()).real*s).sum() for s in sh)/w.sum()
x=a['X'];y=b['X']; print(A,'shared',len(i),'winner vs winner %.2f'%cc(x[i,0],y[j,0]),'opposite hand %.2f'%cc(x[i,0],y[j,0].conj()),'top5 x top5',np.round([[cc(x[i,p],y[j,q]) for q in range(5)] for p in range(5)],2).tolist())

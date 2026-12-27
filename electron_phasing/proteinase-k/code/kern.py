"""regress residuals on cos/sin of the true triplet phase in bins of the model kernel; split by crystal"""
import sys; F=sys.argv[1:]; sys.path[:0]=['/home/user/pk/code']; from gate import *
X={x['run']:x for x in pickle.load(open('gB.pkl','rb'))+pickle.load(open('g1.pkl','rb'))}
for f in F:
    P=pickle.load(open(f,'rb')); dm=1/np.linalg.norm(P['Hu']@P['B'].T,axis=1).max(); phi,Fc,ok=truth(P,dm*.97,*(['sv/ref.pdb'] if '7.' in f else [])); O=P['OB']; j=O['jj']
    good=ok[O['fa']]&ok[O['fq']]&ok[O['fg']]; T=O['sa']*phi[O['fa']]+O['sq']*phi[O['fq']]+O['sG']*phi[O['fg']]+O['ph']; g=O['g'][j]; C=O['C']; c=O['ci'][j]
    for k in range(c.max()+1):
        x=X[P['runs'][k]]; r=[]
        for part in (C.real*np.cos(T),-C.imag*np.sin(T)):
            m=good&(c==k); s=(g*part)[m]; r.append(s.sum()/np.sqrt((s**2).sum()))
        fm=x['frame']; print(f,x['run'],'real part z %.1f imag part z %.1f'%tuple(r),'det A>0 %s'%(np.linalg.det(x['A'][0])>0),'axis',np.round(x['axis'],2),'s0',np.round(x['s0'],4),'phi/frame slope %.2f deg'%np.degrees(np.polyfit(x['frame'],x['phi'],1)[0]),'T',P['T'][k],flush=True)

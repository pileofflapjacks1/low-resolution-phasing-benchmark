import sys; F=sys.argv[1:]; sys.path[:0]=['/home/user/pap/code','/home/user/pk/code']; from gate import *
for a in F:
    f,ref=a.split('@'); P=pickle.load(open(f,'rb')); dm=1/np.linalg.norm(P['Hu']@P['B'].T,axis=1).max(); phi,Fc,ok=truth(P,dm*.97,*([ref] if ref else [])); P['W']=np.where(ok[P['tri']].all(1),P['W'],0); o=ordering(P,1024); S=scramble(P,5); k=ok&P['good']; print(f,ref or '7SKX deposited','F cc %.2f'%np.corrcoef(P['F'][k],Fc[k])[0,1],'z %.1f quad %.1f'%zs(P,phi,o)[:2],'mirror %.1f'%zs(P,-phi,o)[0],'scr %.1f'%zs(S,phi,ordering(S,1024))[0],'terms',zs(P,phi,o)[2],flush=True)

import sys; sys.path.insert(0,'/home/user/ed/code'); from joint import *; from sspence.response import convert,shuffle
n,starts,sw=map(int,sys.argv[1:4]); S={}
for h in 'AB':
    T=pickle.load(open('/home/user/ed/out/tab_%s.pkl'%h,'rb')); 
    for lab,pm in ((h,None),(h+'s',[shuffle(T,170001818,1)])):
        if lab[-1]=='s' and len(sys.argv)<=4: continue
        d,t=convert([T],pm); P=topack(d,t); o=d['order'][:n]; R=run(P,o,starts,sw,1); print(lab,n,[round(r[0]) for r in R[:5]],'median',round(np.median([r[0] for r in R])),flush=True)
        S[lab]=({tuple(P['Hu'][i]):P['F'][i]*np.exp(1j*R[0][1][i]) for i in o},P,o,R[0][1])
pickle.dump({k:v[0] for k,v in S.items()},open('/home/user/ed/out/half_maps_%d.pkl'%n,'wb'))
def c2(a,b,m=False): k=[i for i in a if i in b]; H=np.array(k);X=np.array([a[i] for i in k]);Y=np.array([b[i] for i in k]); return round(float(cc(H,X,Y.conj() if m else Y)[0]),3),len(k)
print('halves',c2(S['A'][0],S['B'][0]),'mirror',c2(S['A'][0],S['B'][0],True)); 
if 'As' in S: print('scrambled halves',c2(S['As'][0],S['Bs'][0]))
for k in S: print(k,'vs structure',truecc(S[k][1],S[k][3],S[k][2]))

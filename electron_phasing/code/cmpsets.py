"""cmpsets.py a b : agreement between two solutions, then each against the deposited model"""
import sys; sys.path.insert(0,'/home/user/ed/code'); from joint import *
def L(f): P=pickle.load(open('/home/user/ed/out/%s.pkl'%f,'rb')); o,R=pickle.load(open('/home/user/ed/out/%s_1024_sol.pkl'%f,'rb')); return P,o,R
def m(f): P,o,R=L(f); return {tuple(P['Hu'][i]):P['F'][i]*np.exp(1j*R[0][1][i]) for i in o}
def c2(a,b,M=False): k=[i for i in a if i in b]; H=np.array(k);X=np.array([a[i] for i in k]);Y=np.array([b[i] for i in k]); return round(float(cc(H,X,Y.conj() if M else Y)[0]),3),len(k)
a,b=sys.argv[1:3]; print(a,'vs',b,c2(m(a),m(b)),'mirror',c2(m(a),m(b),True))
for f in (a,b): P,o,R=L(f); print(f,'vs structure',truecc(P,R[0][1],o),'mirror',truecc(P,R[0][1],o,True))

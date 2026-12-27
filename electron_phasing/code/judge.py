"""judge.py starts : half-set searches, shuffled controls, then (only at the end) comparison with the deposited models"""
import pickle,time; from fast import *
import os
OUT='/home/user/ed/out/'
def solve(n,starts=96,nref=1024):
    P=pickle.load(open(OUT+n+'.pkl','rb')); o,arr=compact(P,nref); W=np.abs(arr[-1]);ptr=arr[0]; loc=np.median([W[ptr[i]:ptr[i+1]].max(initial=0) for i in range(nref//4)])
    s,R=go(P,nref,starts,0,seed=1000,Tl=loc*np.r_[np.linspace(.9,.6,1500),np.linspace(.6,.02,100)]); pickle.dump((s,R[:20]),open(OUT+n+'_sol.pkl','wb')); print(n,'triplets in use',len(arr[-1])//3 if 0 else len(arr[1])//3,'scores',[round(r[0]) for r in R[:8]],'median',round(np.median([r[0] for r in R])),flush=True)
def mapof(n,k=0):
    P=pickle.load(open(OUT+n+'.pkl','rb')); s,R=pickle.load(open(OUT+n+'_sol.pkl','rb')); return {int(P['key'][i]):(P['Hu'][i],P['F'][i]*np.exp(1j*R[k][1][i])) for i in s if P['good'][i]}
def cmp(a,b,inv=False):
    k=sorted(a.keys()&b.keys()); H=np.array([a[i][0] for i in k]); X=np.array([a[i][1] for i in k]);Y=np.array([b[i][1] for i in k]); return round(float(cc(H,X,Y.conj() if inv else Y)[0]),3),len(k)

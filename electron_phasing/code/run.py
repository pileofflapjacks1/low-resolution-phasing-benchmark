"""run.py exported.pkl : split, prepare 4 weight sets (A,B, shuffled A,B) in parallel, save"""
import sys,time; sys.path.insert(0,'/home/user/ed/code'); from half import *; from multiprocessing import get_context
def job(a):
    X,sh,name=a; import io,contextlib; f=io.StringIO()
    import numba; numba.set_num_threads(1)
    with contextlib.redirect_stdout(f): P=prep(X,sh)
    P['runs']=[x['run'] for x in X]; pickle.dump(P,open('/home/user/ed/out/%s.pkl'%name,'wb')); return name,f.getvalue()
if __name__=='__main__':
    import os; os.makedirs('/home/user/ed/out',exist_ok=True)
    X=load(sys.argv[1],dmin=2.0); keep=[x for x in X if x['ccin']>=.35 and np.median(x['I']/np.sqrt(x['V']))>=1]; keep.sort(key=lambda x:x['run']); p=np.random.default_rng(20261224).permutation(len(keep)); h=len(keep)//2
    A=[keep[i] for i in p[:h]];B=[keep[i] for i in p[h:]]; print(len(X),'crystals, kept',len(keep),[x['run'] for x in A],[x['run'] for x in B],flush=True)
    with get_context('spawn').Pool(4) as pool:
        for n,t in pool.imap(job,[(A,None,'A'),(B,None,'B'),(A,11,'As'),(B,12,'Bs')]): print('==',n);print(t,flush=True)

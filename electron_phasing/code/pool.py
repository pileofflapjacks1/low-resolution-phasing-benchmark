"""Step 4: pooled crystals of both sets, one random split, weights for each half and scrambled halves"""
import sys; sys.path.insert(0,'/home/user/ed/code'); from half import *; from set2 import job; from multiprocessing import get_context
if __name__=='__main__':
    X=load('/tmp/m.pkl',2.0,verbose=False); r1=(open('/home/user/ed/A.txt').read()+' '+open('/home/user/ed/B.txt').read()).split(); r2=pickle.load(open('/home/user/ed/out/set2.pkl','rb'))['runs']; K=sorted([x for x in X if x['run'] in r1 or x['run'] in r2],key=lambda x:x['run'])
    # same indexing convention as the set-1 solution is not needed for halves: both halves come from one joint assignment
    p=np.random.default_rng(20261225).permutation(len(K)); h=len(K)//2; P1=[K[i] for i in p[:h]];P2=[K[i] for i in p[h:]]; print(len(K),[x['run'] for x in P1],[x['run'] for x in P2],flush=True)
    with get_context('spawn').Pool(2) as q:
        for n in q.imap(job,[(P1,None,'H1'),(P2,None,'H2'),(P1,41,'H1s'),(P2,42,'H2s')]): print(n,flush=True)

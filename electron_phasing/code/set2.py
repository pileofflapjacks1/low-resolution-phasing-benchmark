"""set2.py : common indexing of set 2 against set 1, selection, weights (measured + scrambled) with the frozen software"""
import sys; sys.path.insert(0,'/home/user/ed/code'); from half import *; from multiprocessing import get_context
def job(a):
    X,sh,name=a; import numba; numba.set_num_threads(2); P=prep(X,sh); P['runs']=[x['run'] for x in X]; pickle.dump(P,open('/home/user/ed/out/%s.pkl'%name,'wb')); return name
if __name__=='__main__':
    a=pickle.load(open('/home/user/ed/out.pkl','rb')); b=pickle.load(open('/home/user/ed/out2.pkl','rb')); pickle.dump(a+b,open('/tmp/m.pkl','wb')); runs=(open('/home/user/ed/A.txt').read()+' '+open('/home/user/ed/B.txt').read()).split()
    X=load('/tmp/m.pkl',2.0,verbose=False); f1=__import__('json').load(open('/home/user/ed/flip.json')); D={c['run']:c for c in a+b}
    def flip(x): c=D[x['run']]; q=c['h'][(c['part']>.9)&(c['V']>0)&(c['frame']>1.5)&(c['frame']<293.5)]; B=bmat(CELL)[0]; m=np.linalg.norm(q@B.T,axis=1)<.5; return 1 if (q[m]==x['h']).all() else -1
    s={x['run']:flip(x) for x in X}; same=np.mean([s[r]==f1[r] for r in runs]); g=1 if same>.5 else -1; print('set 1 indexing kept for',max(same,1-same))
    if g<0:
        for x in X: x['h']=x['h']*F2; x['A']=x['A']*F2[None,None,:]
    __import__('json').dump({r:v*g for r,v in s.items() if r[0]=='L'},open('/home/user/ed/flip2.json','w'))
    S1=[x for x in X if x['run'] in runs]; S2=[x for x in X if x['run'][0]=='L']; 
    for x in S2: print(x['run'],len(x['h']),'I/s %.1f'%np.median(x['I']/np.sqrt(x['V'])),'cc %.2f / %.2f'%(x['ccin'],x['ccout']))
    K=[x for x in S2 if x['ccin']>=.35 and np.median(x['I']/np.sqrt(x['V']))>=1]; print('set 2 kept',len(K),'of',len(S2),'obs',sum(len(x['h']) for x in K),flush=True)
    tag=sys.argv[1] if len(sys.argv)>1 else 'set2'
    with get_context('spawn').Pool(2) as p: print(p.map(job,[(K,None,tag),(K,31,tag+'s')]))

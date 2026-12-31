"""second way to choose cores: grow greedily from many strong links, always adding the reflection most strongly tied to the group; keep the densest group of each size (uses link strength only, no phases)"""
import sys; sys.path[:0]=['/home/user/sp','/home/user/pk/code']; from gate import *; from pipe4 import adjacency; import numba as nb
@nb.njit(cache=True)
def greedy(ptr,adj,pw,nu,a,b,c,N):
    inn=np.zeros(nu,nb.boolean); g=np.zeros(nu); out=np.empty(N,np.int64); cum=np.zeros(N+1); m=0; new=[a,b,c]; tot=0.
    while m<N:
        if len(new): i=new.pop(0)
        else:
            i=-1;bst=-1.
            for q in range(nu):
                if not inn[q] and g[q]>bst: bst=g[q]; i=q
        tot+=g[i]; inn[i]=True; out[m]=i; m+=1; cum[m]=tot
        for k in range(ptr[i],ptr[i+1]):
            t,j,l=adj[k]
            if inn[j] and not inn[l]: g[l]+=pw[t]
            if inn[l] and not inn[j]: g[j]+=pw[t]
    return out,cum
def order2(P,N=1024,ns=300,at=192):
    ptr,adj,_=adjacency(P); pw=P['pw']; best=None
    for t in np.argsort(-pw)[:ns]:
        a,b,c=P['tri'][t]
        if a==b or b==c or a==c: continue
        o,cu=greedy(ptr,adj,pw,P['nu'],a,b,c,N)
        if best is None or cu[at]>best[1][at]: best=(o,cu)
    return best
if __name__=='__main__':
    P=pickle.load(open(sys.argv[1],'rb')); o,c=order2(P); q=ordering(P,1024)
    for n in (64,128,192,256,384,1024):
        i=np.zeros(P['nu'],bool); i[q[:n]]=True; print(n,'link strength inside: old order %.0f, greedy %.0f'%(P['pw'][i[P['tri']].all(1)].sum(),c[n]))
    np.save(sys.argv[2],o)

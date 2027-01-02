"""lead.py weights pdb indexing n sweeps : SIMULATED data only: settled right phases against 128 random starts, for n reflections"""
import sys,time; t0=time.time(); G='/home/user/gr/'; fn,pdb,ix,n,sw=sys.argv[1],sys.argv[2],sys.argv[3],int(sys.argv[4]),int(sys.argv[5]); sys.argv=['lk',fn,pdb,ix]; src=open(G+'code/lk.py').read().split('def S(m,n)')[0]; exec(src)
sys.path[:0]=['/home/user/cg','/home/user/sp','/home/user/pk/code']; from beam5 import *
o=ordering(P,n); o=o[np.isin(o,P['tri'][abs(P['W'])>0])]; E=Eng(P,o); h=cal(E); lo=h(.95); q=E.quench(E.run(np.repeat(np.exp(1j*p[o])[:,None],32,1),np.linspace(h(.85),lo,300),1),lo,2); e1=energies(E,q); c=abs((q*np.exp(-1j*p[o])[:,None]).mean(0))
def job(s): return energies(E,E.quench(E.run(E.rand(s),np.linspace(h(.4),lo,sw),s),lo,s+1))
with get_context('fork').Pool(3) as po: r=np.concatenate(po.map(job,[900+10*i for i in range(3)]))
m=np.zeros(P['nu'],bool); m[o]=True; m=m[t].all(1); print(fn,'n',len(o),'links',m.sum(),'strength %.1f'%(v[m].real.sum()/np.sqrt((abs(W[m])**2).sum()/2)),'settled right %.0f (still right %.2f) random %.0f sd %.1f LEAD %.1f'%(np.median(e1),np.median(c),np.median(r),r.std(),(np.median(e1)-np.median(r))/r.std()),round(time.time()-t0),'s',flush=True)

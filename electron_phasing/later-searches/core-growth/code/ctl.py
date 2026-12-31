"""ctl.py WEIGHTS REF A|B seconds seed : ordinary search for a given wall time"""
import sys,time; t0=time.time(); sys.path[:0]=['/home/user/cg','/home/user/sp','/home/user/pk/code','/mnt/project-files/electron-phasing/rounds']; import beam5; from beam5 import *; import bench
fn,ref,kind,bud,seed=sys.argv[1],sys.argv[2],sys.argv[3],float(sys.argv[4]),int(sys.argv[5])
if ref=='crambin' and kind=='A': P,o=bench.load(('crambin',fn[8:],1024,''),False)
else: P=load(fn,False); o=ordering(P,1024)
E=Eng(P,o)
if kind=='B': h=cal(E); hi,lo=h(.4),h(.95)
else: hi,lo=1.5*E.loc,.5*E.loc
def job(s):
    if time.time()-t0>bud: return None
    z=E.quench(E.run(E.rand(s),np.linspace(hi,lo,1500),s),lo if kind=='B' else .45*E.loc,s+1); return energies(E,z),z.astype(np.complex64)
with get_context('fork').Pool(4) as p: R=[r for r in p.imap_unordered(job,[seed*10**6+10*i for i in range(5000)],chunksize=1) if r is not None]
w=time.time()-t0; e=np.concatenate([r[0] for r in R]); z=np.concatenate([r[1] for r in R],1); J=J3(P,o,ref); k=np.argsort(-e); c=np.array([J.one(z[:,i]) for i in k[:512]])
print('CONTROL',kind,fn.split('/')[-1],'starts',len(e),'wall %.0f s'%w,'| top score %.0f median %.0f | cc of top %.2f, right among best 512: %d, best cc %.2f'%(e.max(),np.median(e),c[0],(c>=.5).sum(),c.max()),flush=True)

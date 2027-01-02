"""c.py name ncryst deg nmul seed : expected strength; for candidates a DIFFERENT protein is placed in their cell, their own structure is not opened"""
import sys,os; sys.path[:0]=['/home/user/cand/m','/home/user/feas','/home/user/ed/code']; os.chdir('/home/user/feas'); sys.path.insert(0,'/home/user/cand/m'); import feas,numpy as np,gemmi,time
from feas import *; from pipe import ordering
old=feas.ops
def ops(sg):
    if sg in('P1','P21','P212121','P43212'): return old(sg)
    return [(np.array(q.rot)//24,np.array(q.tran)/24.) for q in gemmi.SpaceGroup(sg).operations()]
feas.ops=ops
S=dict(ly=('9orz.ent','P43212',200,None),pa=('9nae.ent','P212121',200,None),
 gr=('7skx.ent','I 2 3',300,(103.3,103.3,103.3,90,90,90)),
 uo=('7skx.ent','I 2 2 2',300,(79.5,95.5,104.5,90,90,90)),
 ta=('9nae.ent','P 41 21 2',200,(58,58,150.5,90,90,90)),
 m1=('9nae.ent','P 21 21 21',300,(59.5,67.4,80.2,90,90,90)), r2=('7skx.ent','P 21 21 21',300,(74,84,114,90,90,90)),
 tl=('7skx.ent','P 61 2 2',200,(92.8,92.8,128.,90,90,120)))
nm,nc,deg,nmul,seed=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]),int(sys.argv[5]); f,sg,kv,cell=S[nm]
if cell:
    r=np.random.default_rng(seed); st=gemmi.read_structure(f,format=gemmi.CoorFormat.Pdb); st.cell=gemmi.UnitCell(*cell); st.spacegroup_hm=sg; q=r.normal(size=4); q/=np.linalg.norm(q); w,x,y,t=q; R=np.array([[1-2*(y*y+t*t),2*(x*y-t*w),2*(x*t+y*w)],[2*(x*y+t*w),1-2*(x*x+t*t),2*(y*t-x*w)],[2*(x*t-y*w),2*(y*t+x*w),1-2*(x*x+y*y)]]); X=[a for m in st for c in m for s in c for a in s]; c0=np.mean([a.pos.tolist() for a in X],0); sh=r.random(3)*np.array(cell[:3])
    for a in X: a.pos=gemmi.Position(*(R@(np.array(a.pos.tolist())-c0)+sh))
    f='/tmp/cand_%s_%d.pdb'%(nm,os.getpid()); st.remove_waters(); st.write_pdb(f)
t=time.time(); z=Crystal(f,sg,3.0,kv); fam=np.zeros(z.nu,bool); fam[np.argsort(-abs(z.F)*z.keep)[:1331]]=True
P=simulate(z,nc,deg,3.0,.4,seed,fams=fam,nmul=nmul); o=ordering(P,1024); q,m=zscore(P,z.phi,o)
print(nm,f'{nc}x{deg:g} noise x{nmul:g} seed {seed}: unique {z.keep.sum()} mult {P["mult"][P["mult"]>0].mean():.0f} links {m} strength {q:.1f}',round(time.time()-t),'s',flush=True)

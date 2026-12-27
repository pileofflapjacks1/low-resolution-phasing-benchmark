import sys; sys.argv=['x']; sys.path[:0]=['/home/user/pk/code']; from search import *; import gemmi
P=pickle.load(open('qC.pkl','rb')); a=np.load('qC_hot_n1024_s2.npz'); o=a['o']; phi,Fc,ok=truth(P,2.91,'/home/user/feas/7skx.pdb'); C=Cor(P,o,phi,Fc); st=gemmi.read_structure('/home/user/feas/7skx.pdb'); cell=gemmi.UnitCell(67.7,67.7,107.2,90,90,90)
xyz=[(r.seqid.num,at.name,at.pos) for r in st[0][0] for at in r if r.seqid.num<=279 and r.name!='HOH']
def grid(p):
    x=max(C.sh,key=lambda s:(C.mu*C.F*C.Fc*(p*C.t.conj()).real*s).sum()); out=[]
    for sg in (1,-1):
        F=C.F*p*x*np.exp(2j*np.pi*P['off'][o]); F=F.conj() if sg==1 else F
        m=gemmi.Mtz(with_base=True); m.spacegroup=gemmi.SpaceGroup('P 43 21 2'); m.set_cell_for_all(cell); m.add_dataset('x'); m.add_column('F','F'); m.add_column('P','P'); m.set_data(np.c_[P['Hu'][o],abs(F),np.degrees(np.angle(F))].astype(np.float32)); m.ensure_asu(); g=m.transform_f_phi_to_map('F','P',sample_rate=4); g.normalize(); f=lambda q:g.interpolate_value(cell.fractionalize(gemmi.Position(*st.cell.fractionalize(q).tolist()) if 0 else gemmi.Position(*(np.array(q.tolist())*[67.7/st.cell.a]*1)))) if 0 else g.interpolate_value(st.cell.fractionalize(q)); out.append((np.mean([f(q) for _,_,q in xyz]),g,m))
    return max(out,key=lambda t:t[0])
for n,p in (('solved',a['X'][:,0]),('true',C.t)): d,g,m=grid(p); print(n,'mean density at atoms %.2f sigma'%d); G=(g,m) if n=='solved' else G
g,m=G; m.write_to_file('solved_from_random.mtz')
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
ca=np.array([q.tolist() for _,n,q in xyz if n=='CA']); c=ca.mean(0); fig,ax=plt.subplots(1,2,figsize=(11,5.6)); u=np.linspace(-26,26,130)
for k,z0 in enumerate((-4,6)):
    im=np.mean([[[g.interpolate_value(st.cell.fractionalize(gemmi.Position(c[0]+x,c[1]+y,c[2]+z0+dz))) for x in u] for y in u] for dz in (-1.5,0,1.5)],0); ax[k].contourf(u,u,im,levels=[.6,1.1,1.7,2.4,9],cmap='Blues'); 
    al=np.array([q.tolist() for _,_,q in xyz])-c; s=abs(al[:,2]-z0)<2; ax[k].plot(al[s,0],al[s,1],'.',color='#c0392b',ms=3.5); ax[k].set(xlim=(-26,26),ylim=(-26,26),aspect='equal',xlabel='Å',title='Slice %d'%(k+1))
fig.suptitle('Proteinase K at 3 Å. Blue: map from random phases. Red dots: known atoms'); fig.tight_layout(); fig.savefig('map.png',dpi=110)

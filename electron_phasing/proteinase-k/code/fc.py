import sys; sys.path[:0]=['/home/user/pk/code']; from gate import *; import gemmi
P=pickle.load(open('p2.pkl','rb')); st=gemmi.read_structure('/home/user/feas/7skx.ent'); st.remove_hydrogens(); phi,Fc,ok=truth(P,2.91); q=np.linalg.norm(P['Hu']@P['B'].T,axis=1); g=P['good']&ok&(Fc>0)
def fcalc(st):
    dc=gemmi.DensityCalculatorE(); dc.d_min=2.8; dc.set_refmac_compatible_blur(st[0]); dc.grid.setup_from(st); dc.put_model_density_on_grid(st[0]); gr=gemmi.transform_map_to_f_phi(dc.grid); return np.array([gr.get_value(*map(int,h)) for h in P['Hu']])
f=fcalc(st); print('mine vs gemmi amplitude cc',np.corrcoef(Fc[g],abs(f)[g])[0,1],'phase agreement',abs((f*Fc*np.exp(1j*(phi+2*np.pi*P['off'])))[g].sum())/np.sqrt((abs(f)[g]**2).sum()*(Fc[g]**2).sum()))
cell=(68.3,68.3,103.8,90,90,90)
s2=st.clone(); fr=[s2.cell.fractionalize(c.atom.pos) for c in s2[0].all()]; s3=st.clone(); nc=gemmi.UnitCell(*cell)
# rigid body moved to the new cell (centroid keeps its fractional place)
pos=np.array([list(c.atom.pos) for c in st[0].all()]); c0=pos.mean(0); cf=st.cell.fractionalize(gemmi.Position(*c0)); shift=np.array(list(nc.orthogonalize(cf)))-c0
for c in s3[0].all(): p=c.atom.pos; c.atom.pos=gemmi.Position(*(np.array(list(p))+shift))
s3.cell=nc; s3.setup_cell_images(); f3=fcalc(s3)
for nm,a in (('7skx',abs(f)),('moved to our cell',abs(f3))): print(nm,'cc measured',[(round(1/b,1),round(float(np.corrcoef(P['F'][k],a[k])[0,1]),2)) for u,b in ((.02,.12),(.12,.18),(.18,.24),(.24,.29),(.29,.334)) for k in [g&(q>u)&(q<=b)]])

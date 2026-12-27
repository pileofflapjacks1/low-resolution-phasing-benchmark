from stdref import *; import time
half,name=sys.argv[1:3]; P=pickle.load(open('/home/user/ed/out/%s_ob.pkl'%half,'rb')); mod=read('m_%s.pdb'%name); L=place(P,mod,nrot=5000,ntop=12,seed=1); wpdb('m_%s.pdb'%name,*L[0][1:],W+half+name+'.pdb'); np.save(W+half+name+'_pl.npy',np.array([L[0][0],L[0][1],L[0][2]],dtype=object),allow_pickle=True)
f=phases(P,mod,*L[0][1:]); s=gemmi.read_structure(W+half+name+'.pdb'); x=np.array([list(c.atom.pos) for c in s[0].all()]); print('fit',L[0][0],s.cell,s.spacegroup_hm)
gemmi.set_leak_warnings(False); dc=gemmi.DensityCalculatorE(); dc.d_min=2.0; dc.set_refmac_compatible_blur(s[0]); dc.grid.setup_from(s); dc.put_model_density_on_grid(s[0]); gr=gemmi.transform_map_to_f_phi(dc.grid); fc=np.array([gr.get_value(*map(int,h)) for h in P['Hu']])
k=P['good']&(abs(f)>0); print('placed model file vs mine: phase agreement',abs((fc*f.conj())[k].sum())/np.sqrt((abs(fc[k])**2).sum()*(abs(f[k])**2).sum()), 'conj',abs((fc*f)[k].sum())/np.sqrt((abs(fc[k])**2).sum()*(abs(f[k])**2).sum()))
t=time.time(); m,H,g=refine(P,half+name,half+name+'.pdb'); print(m.column_labels(),time.time()-t)

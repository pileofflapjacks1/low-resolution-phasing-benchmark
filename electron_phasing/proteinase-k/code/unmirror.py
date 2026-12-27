"""the .ser images are stored mirrored: undo it in the geometry (mirror along the rotation axis y, relabel h -> -h to keep a right-handed cell)"""
import pickle,numpy as np
D=np.diag([1.,-1.,1.]); X=pickle.load(open('gB.pkl','rb'))
for x in X:
    if x['run'][0] in 'abcd': x['A']=-np.einsum('ij,njk->nik',D,x['A']); x['h']=-x['h']; x['s0']=D@x['s0']; x['axis']=-D@x['axis']
pickle.dump(X,open('gC.pkl','wb'))

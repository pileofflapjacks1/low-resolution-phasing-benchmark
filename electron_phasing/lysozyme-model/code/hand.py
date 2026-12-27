from m3 import *
os.chdir('/home/user/ly')
for f in ('w3.pkl','w4.pkl'):
    P=pickle.load(open(f,'rb')); a=fc(P,gemmi.read_structure('mr2.pdb')); o=ordering(P,1024); print(f,'placed predicted model z %.1f quad %.1f terms %d'%zs(P,np.angle(a),o),'other hand %.1f'%zs(P,-np.angle(a),o)[0],flush=True)

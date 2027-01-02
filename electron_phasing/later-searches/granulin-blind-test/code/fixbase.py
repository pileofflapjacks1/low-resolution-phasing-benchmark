"""fixbase.py in.pkl sg out.pkl : phases measured from each centric reflection's allowed value (0/pi afterwards), as the search assumes"""
import sys,pickle,numpy as np; from sspence.symmetry import SymMap
P=pickle.load(open(sys.argv[1],'rb')); m=SymMap(sys.argv[2]).map(P['Hu']); b=np.where(P['cen'],m['base'],0.); assert (m['centric']==P['cen']).all(); P['W']=P['W']*np.exp(1j*(P['sgn']*b[P['tri']]).sum(1)); P['off']=-b/2/np.pi; P['auth']=True; pickle.dump(P,open(sys.argv[3],'wb')); print(sys.argv[3],'centric',P['cen'].sum(),'with base not 0:',(b>1e-6).sum())

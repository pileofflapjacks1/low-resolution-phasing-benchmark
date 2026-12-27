import sys; sys.path[:0]=['/home/user/pk/code']; from gate import *; os.chdir('/home/user/ly')
P=pickle.load(open('w3.pkl','rb')); F=P['F']; R={}
for r in ('/home/user/feas/9orz.ent','193l.ent','5k7o.ent','6zey.ent'):
    try: phi,Fc,ok=truth(P,2.9,r)
    except Exception as e: print(r,e); continue
    k=ok&P['good']; R[r]=Fc; print(r,'cc with data %.2f'%np.corrcoef(F[k],Fc[k])[0,1],'cc with 9orz %.2f'%np.corrcoef(R['/home/user/feas/9orz.ent'][k],Fc[k])[0,1],[(int(P['Hu'][i][0]),int(Fc[i])) for i in range(len(F)) if (P['Hu'][i][1:]==0).all()])

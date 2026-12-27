import pickle,numpy as np
X=pickle.load(open('L.pkl','rb'))
for x in X[::4]:
    y=x['I']*abs(x['D']); m=x['q']<.34; o=np.argsort(-abs(y)*m)[:7]; print(x['run'],'median|y| %.2f'%np.median(abs(y[m])),[(tuple(int(v) for v in x['h'][i]),int(x['I'][i]),int(x['V'][i]**.5),round(float(x['D'][i]),3),round(float(x['q'][i]),3),round(float(x['frame'][i]),1)) for i in o])

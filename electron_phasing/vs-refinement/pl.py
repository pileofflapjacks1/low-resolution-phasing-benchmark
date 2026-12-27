from stdref import *
for ds in ('T20','T10'):
    P=pickle.load(open('/home/user/ed/out/%s_ob.pkl'%ds,'rb'))
    for n in ('1okh','pred1','2plh','3szs'): pickle.dump(place(P,read('m_%s.pdb'%n),nrot=5000,ntop=60,seed=1)[0],open(W+ds+n+'_pl.pkl','wb')); open(W+ds+n+'.ok','w').write('')

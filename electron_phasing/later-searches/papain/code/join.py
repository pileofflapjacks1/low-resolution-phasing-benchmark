import pickle,sys; from pathlib import Path
pickle.dump([pickle.load(open('/home/user/pap/L_%s.pkl'%n,'rb'))[0] for n in sys.argv[1:]],open('/home/user/pap/L.pkl','wb'))

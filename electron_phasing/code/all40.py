"""my own software end to end on all 40 crystals: weights (pipe.prepare) and search (fast.heat), measured and scrambled"""
import sys; sys.path.insert(0,'/home/user/ed/code'); from half import *; from multiprocessing import get_context
def job(a):
    X,sh,name=a; import numba; numba.set_num_threads(2); P=prep(X,sh); pickle.dump(P,open('/home/user/ed/out/%s.pkl'%name,'wb')); return name
if __name__=='__main__':
    runs=(open('/home/user/ed/A.txt').read()+' '+open('/home/user/ed/B.txt').read()).split(); X=[x for x in load('/home/user/ed/out.pkl',2.0,verbose=False) if x['run'] in runs]; print(len(X))
    with get_context('spawn').Pool(2) as p: print(p.map(job,[(X,None,'mine40'),(X,21,'mine40s')]))

"""solve1.py names.. : frozen search, 1024 reflections, 96 starts, highest score; saves, prints scores only (no structure)"""
import sys; sys.path.insert(0,'/home/user/ed/code'); from joint import *
for f in sys.argv[1:]:
    P=pickle.load(open('/home/user/ed/out/%s.pkl'%f,'rb')); o=ordering(P,1024); R=run(P,o,96,1500,1); pickle.dump((o,R[:10]),open('/home/user/ed/out/%s_1024_sol.pkl'%f,'wb')); print(f,'scores',[round(r[0]) for r in R[:6]],'median',round(np.median([r[0] for r in R])),flush=True)

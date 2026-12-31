import subprocess,os; os.chdir('/home/user/cg'); env='. /home/user/pk/code/env2.sh; '; O='/mnt/project-files/electron-phasing/few-crystals/'
C=[(1,24),(2,16),(1,20),(2,12),(1,16),(2,20),(1,28),(2,8),(1,12)]; jobs=[(s,n,k,'') for k in range(5) for s,n in C]; jobs[18:18]=[(1,24,0,'s'),(2,12,0,'s'),(1,16,0,'s'),(2,20,0,'s')]
for s,n,k,x in jobs:
    w=f'/home/user/cg/few/a{s}_{n}_{k}{x}.pkl'; a=w[:-4]+'.npz'
    if not os.path.exists(w): subprocess.run(env+f'python3 -W ignore mk2.py {s} {n} {k} {"s" if (s,n) in ((1,24),(2,12),(1,16),(2,20)) and k==0 else ""} > few/prep.log 2>&1',shell=True)
    if not os.path.exists(a): subprocess.run(env+f'python3 -W ignore few.py {w} {a} {"scr" if x else ""} >> few/loga.txt 2>&1',shell=True)
    subprocess.run(env+f'python3 -W ignore jf.py {w} {a} >> few/loga.txt 2>&1; cp few/loga.txt {O}loga.txt; cp {a} {O}',shell=True)
open('few/done','w').write('1')

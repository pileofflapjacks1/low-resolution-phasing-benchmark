"""controls on solved sets first; stops when a clear win is impossible"""
import re,subprocess,time,os
os.chdir('/home/user/cg')
while not os.path.exists('q3.done'): time.sleep(2)
S={}
for n in range(11,17):
    for N in (24,20):
        t=f't_{N}_{n}'; m=re.search(r'known structure (-?[\d.]+).* ([\d]+) s$',[l for l in open(f'e_{t}.txt') if l.startswith('ANSWER')][0].strip()); S[t]=(float(m[1]),float(m[2]))
sol=[t for t in S if S[t][0]>=.5]; print('growth solved',sol,flush=True); d={'A':len(sol),'B':len(sol)}  # best possible lead for each control
def run(t,k):
    r=subprocess.run(f'. /home/user/pk/code/env2.sh; timeout 900 python3 -W ignore ctl.py crambin:{t} crambin {k} {S[t][1]} 31',shell=True,capture_output=True,text=True,cwd='/home/user/cg').stdout; print(r.strip(),flush=True); return float(re.search(r'cc of top (-?[\d.]+)',r)[1])>=.5
if len(sol)>=4:
    for t in sol+[t for t in S if t not in sol]:
        for k in 'BA':
            if run(t,k): d[k]-=1
        print(t,'largest possible lead',d,flush=True)
        if min(d.values())<4: print('CLEAR WIN IMPOSSIBLE, stop'); break
    else: print('CLEAR WIN')
else: print('CLEAR WIN IMPOSSIBLE, stop')
print('q4 done',flush=True)

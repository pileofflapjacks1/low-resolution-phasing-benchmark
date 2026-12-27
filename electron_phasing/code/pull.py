"""stream one file to stdout in order, fetching 32 MB ranges over a few connections, with retries"""
import subprocess,sys,time
from concurrent.futures import ThreadPoolExecutor
url,total,nc=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); C=32<<20
def get(i):
    a,b=i*C,min(total,(i+1)*C)-1
    for k in range(20):
        r=subprocess.run(['curl','-sSfL','-m','300','-r','%d-%d'%(a,b),url],stdout=subprocess.PIPE,stderr=subprocess.PIPE)
        if len(r.stdout)==b-a+1: return r.stdout
        time.sleep(3+3*k)
    raise SystemExit('range failed %d'%i)
n=(total+C-1)//C; q=[]
with ThreadPoolExecutor(nc) as ex:
    nx=0
    for i in range(n):
        while nx<n and nx<i+nc+2: q.append(ex.submit(get,nx)); nx+=1
        sys.stdout.buffer.write(q.pop(0).result())
        if i%8==0: sys.stderr.write('%s %d/%d\n'%(time.strftime('%X'),i,n)); sys.stderr.flush()
sys.stdout.buffer.flush()

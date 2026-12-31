import sys,time,struct,urllib.request
u,n=sys.argv[1],int(sys.argv[2])
def get(a,b):
    for t in range(6):
        try:
            r=urllib.request.urlopen(urllib.request.Request(u,headers={'Range':'bytes=%d-%d'%(a,b)}),timeout=15); assert r.status==206; return r.read()
        except Exception as e: err=e; time.sleep(2)
    raise err
t=get(n-65536,n-1); i=t.rfind(b'PK\x06\x06'); 
if i>=0: size,off=struct.unpack('<QQ',t[i+40:i+56])
else: i=t.rfind(b'PK\x05\x06'); size,off=struct.unpack('<II',t[i+12:i+20])
c=get(off,off+size-1); p=0
while c[p:p+4]==b'PK\x01\x02':
    LO=struct.unpack('<I',c[p+42:p+46])[0]; cs,us,nl,xl,cl=struct.unpack('<IIHHH',c[p+20:p+34]); nm=c[p+46:p+46+nl].decode(); x=c[p+46+nl:p+46+nl+xl]; q=0
    while q+4<=len(x):
        a,l=struct.unpack('<HH',x[q:q+4]); v=x[q+4:q+4+l]
        if a==1:
            v=list(struct.unpack('<%dQ'%(l//8),v[:l//8*8]))
            if us==0xffffffff: us=v.pop(0)
            if cs==0xffffffff: cs=v.pop(0)
            if LO==0xffffffff: LO=v.pop(0)
        q+=4+l
    if us: print(LO,nm.split('/',1)[-1],'%.2f GB, zipped %.2f, 4k frames %.0f'%(us/1e9,cs/1e9,us/67.11e6))
    p+=46+nl+xl+cl

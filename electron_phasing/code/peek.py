import tarfile,sys,subprocess
p=subprocess.Popen(['lbzip2','-dc',sys.argv[1]],stdout=subprocess.PIPE); t=tarfile.open(fileobj=p.stdout,mode='r|'); n=0
for m in t:
    b=m.name.split('/')[-1]
    if b.startswith('.') or not m.isfile(): continue
    f=t.extractfile(m); d=f.read(5000); print(m.name,m.size)
    if b.endswith('.mrc'):
        import struct; print(struct.unpack('<10i',d[:40]),struct.unpack('<6f',d[40:64]),d[104:108],struct.unpack('<i',d[92:96])); print(d[224:1024].replace(b'\0',b'').decode('latin1')[:500])
        n+=1
    else: print(d[:3000].decode('latin1'))
    if n>=2: break
p.kill()

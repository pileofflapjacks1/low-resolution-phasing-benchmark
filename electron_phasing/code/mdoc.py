import tarfile,sys,subprocess,os
p=subprocess.Popen(['lbzip2','-dc','-n','2',sys.argv[1]],stdout=subprocess.PIPE,bufsize=1<<22); t=tarfile.open(fileobj=p.stdout,mode='r|',bufsize=1<<22)
for m in t:
    b=os.path.basename(m.name); r=os.path.basename(os.path.dirname(m.name))
    if b.endswith('.mdoc') and not b.startswith('.') and r.isalnum():
        d='/home/user/ed/frames/'+r; os.makedirs(d,exist_ok=True); open(d+'/tmp','wb').write(t.extractfile(m).read()); os.rename(d+'/tmp',d+'/meta.mdoc'); print(r,b,flush=True)

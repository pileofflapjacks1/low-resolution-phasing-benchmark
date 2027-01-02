"""conv.py nn : stream one crystal's archive, keep images 1 to 24, sum 2x2 pixels, write SMV"""
import sys,tarfile,re,numpy as np,os
n=sys.argv[1]; out='/home/user/gr/img/gv_'+n; os.makedirs(out,exist_ok=True); info={}
with tarfile.open('/home/user/gr/raw/gv_%s.tar.bz2'%n,'r|bz2') as t:
    for m in t:
        k=re.fullmatch(r'(?:\./)?gv_\d+/gv_\d+_(\d+)\.img',m.name)
        if not m.isfile(): continue
        if not k: print(n,'other file',m.name[:80],m.size); continue
        i=int(k[1]); b=t.extractfile(m).read(); h=dict(re.findall(r'(\w+)=([^;]*);',b[:512].decode('latin1'))); info[i]=(h['OSC_START'],h['PHI'],h['DISTANCE'],h['BEAM_CENTER_X'],h['BEAM_CENTER_Y'],h['OSC_RANGE'],h['TIME'],h['TYPE'],h['SIZE1'])
        if i>24: continue
        a=np.frombuffer(b[int(h['HEADER_BYTES']):],'<u2').reshape(4096,4096).astype(np.uint32); s=a.reshape(2048,2,2048,2).sum((1,3)); info[i]+=(round(a.mean(),1),int(a.max()),int(a.min()))
        hd='{\nHEADER_BYTES=  512;\nDIM=2;\nBYTE_ORDER=little_endian;\nTYPE=unsigned_short;\nSIZE1=2048;\nSIZE2=2048;\nPIXEL_SIZE=0.028;\nDISTANCE=%s;\nPHI=%.3f;\nOSC_START=%.3f;\nOSC_RANGE=0.5;\nTIME=1.0;\nWAVELENGTH=0.0197;\nBEAM_CENTER_X=%s;\nBEAM_CENTER_Y=%s;\nDETECTOR_SN=901;\nBIN=2x2;\n}\n'%(h['DISTANCE'],(i-1)*.5,(i-1)*.5,h['BEAM_CENTER_X'],h['BEAM_CENTER_Y'])
        open('%s/gv_%s_%04d.img'%(out,n,i),'wb').write(hd.encode().ljust(512)+np.minimum(s,65535).astype('<u2').tobytes())
I=sorted(info); print(n,'images',len(I),I[0],I[-1],'gaps' if len(I)!=I[-1]-I[0]+1 else '','osc start first/last',info[I[0]][0],info[I[-1]][0],'phi',info[I[-1]][1],'| dist, beam x y mm, width, time, type, size',sorted({v[2:9] for v in info.values()}),'| mean by image',[info[i][9] for i in I if i<=24][::4],'max',max(info[i][10] for i in I if i<=24),'min',min(info[i][11] for i in I if i<=24),flush=True)

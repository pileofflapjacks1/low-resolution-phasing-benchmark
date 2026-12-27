import sys,re,json,os
for d in sys.argv[1:]:
    m=open(d+'/meta.mdoc').read(); g=lambda k:float(re.search(r'^%s = (\S+)'%k,m,re.M)[1]); n=json.load(open(d+'/meta.json'))['n']
    st=g('TiltAngle'); w=g('DegreesPerSecond')*(0.197030 if json.load(open(d+'/meta.json')).get('offset') else 0.205078)*(1 if g('RotationRate')>0 else -1)
    for k in range(1,n+1):
        r=d+'/f_%04d.raw'%k; a=open(r,'rb').read(); o=st+(k-1)*w
        h="{\nHEADER_BYTES=  512;\nDIM=2;\nBYTE_ORDER=little_endian;\nTYPE=unsigned_short;\nSIZE1=1024;\nSIZE2=1024;\nPIXEL_SIZE=0.056;\nBIN=2x2;\nBIN_TYPE=HW;\nADC=fast;\nCREV=1;\nBEAMLINE=GENERIC;\nDETECTOR_SN=901;\nDATE=Tue May 20 21:00:00 2025;\nTIME=0.2;\nDISTANCE=%.2f;\nTWOTHETA=0.0;\nPHI=%.4f;\nOSC_START=%.4f;\nOSC_RANGE=%.5f;\nWAVELENGTH=0.02508;\nBEAM_CENTER_X=28.672;\nBEAM_CENTER_Y=28.672;\nDENZO_X_BEAM=28.672;\nDENZO_Y_BEAM=28.672;\n}\n"%(g('CameraLength'),o,o,w)
        open(d+'/f_%04d.img'%k,'wb').write(h.encode().ljust(512)+a); os.remove(r)

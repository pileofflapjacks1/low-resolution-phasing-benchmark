"""bs.py name : beam-stop mask from the mean image + beam centre from the halo"""
import sys,numpy as np,glob,pickle; from dials.array_family import flex; from scipy.ndimage import uniform_filter,binary_dilation,label
n=sys.argv[1]; m=np.mean([np.frombuffer(open(f,'rb').read()[512:],'<u2').reshape(2048,2048).astype(float) for f in sorted(glob.glob('/home/user/pap/img/%s/*.img'%n))[::9]],0); s=uniform_filter(m,9); b=s<.35*np.median(m); l,k=label(b); b=binary_dilation(l==np.argmax(np.bincount(l.ravel())[1:])+1,iterations=6); b[:,:8]=1;b[:8]=1;b[-8:]=1;b[:,-8:]=1; print(n,'mask',b.mean().round(4),'level',np.median(m))
np.save('/home/user/pap/bs_%s.npy'%n,b); pickle.dump((flex.bool(np.ascontiguousarray(~b)),),open('/home/user/pap/bs_%s.mask'%n,'wb'))

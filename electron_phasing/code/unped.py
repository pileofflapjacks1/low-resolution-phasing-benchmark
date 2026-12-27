"""remove the constant 800 pedestal from the stored spot boxes and the model, so that the spot-width estimate works"""
import json,sys
e=json.load(open('refined.expt'))
for d in e['detector']:
    for p in d['panels']: p['pedestal']=0; p['trusted_range']=[-1,65535]
for i in e['imageset']: i['pedestal']=''
json.dump(e,open('ref0.expt','w'))
from dials.array_family import flex
r=flex.reflection_table.from_file('refined.refl')
for s in r['shoebox']: pass
sb=r['shoebox']
import numpy as np
med=[]
for i in range(len(sb)):
    s=sb[i]; b=float(np.percentile(s.data.as_numpy_array(),25)); med.append(b); s.data=s.data-b; s.background=s.data*0; sb[i]=s
r['shoebox']=sb; r.as_file('ref0.refl'); print('median box background',np.median(med))

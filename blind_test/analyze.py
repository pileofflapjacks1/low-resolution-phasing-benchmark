import glob,re,sys,numpy as np,os
sol=[];uq=[]
for f in sorted(glob.glob(os.path.join(sys.argv[1],"*.sol"))):
    for l in open(f):
        m=re.match(r"(\d+) ([\d.]+) (\d+) (\d+) ([\d.]+) \| lowestR_err (\d+) \| all ([\d,]+)",l)
        if m: sol.append((m.group(1),float(m.group(2)),int(m.group(3)),float(m.group(5)),int(m.group(6)),[int(x) for x in m.group(7).split(',')]))
for f in sorted(glob.glob(os.path.join(sys.argv[1],"*.u*"))):
    t=open(f).read(); m=re.search(r"(\d+) unique reflections, (\d+) coordinates",t); r=re.search(r"refinement R=([\d.]+)",t)
    st=[(float(a),float(b)) for a,b in re.findall(r"final R=([\d.]+), phase err (\d+)",t)]
    if not (m and r and len(st)==2): continue
    rho=int(m.group(1))/(int(m.group(2))-3); wrong=[x for x,e in st if e>30]
    uq.append((os.path.basename(f),rho,float(r.group(1)),min(wrong) if wrong else None))
ids=set(s[0] for s in sol); print("structures with solver results:",len(ids)," atoms K range",min(s[2] for s in sol),max(s[2] for s in sol))
print("SOLVER: rho bin | cases | lowest-R answer <25deg | any start <25deg | lowest-R answer >30deg")
for lo,hi in [(0,1.6),(1.6,2.1),(2.1,2.6),(2.6,3.0),(3.0,3.5),(3.5,9)]:
    c=[s for s in sol if lo<=s[3]<hi]
    if c: print("%.1f-%.1f | %3d | %3d (%.0f%%) | %3d (%.0f%%) | %3d (%.0f%%)"%(lo,hi,len(c),sum(s[4]<25 for s in c),100*np.mean([s[4]<25 for s in c]),sum(min(s[5])<25 for s in c),100*np.mean([min(s[5])<25 for s in c]),sum(s[4]>30 for s in c),100*np.mean([s[4]>30 for s in c])))
print("ANNEALING: rho bin | cases | truth fits better than every wrong structure found | median truth R | median best wrong R | median law")
for lo,hi in [(0,1.6),(1.6,2.1),(2.1,2.6),(2.6,3.0),(3.0,3.5),(3.5,9)]:
    c=[u for u in uq if lo<=u[1]<hi and u[3] is not None]; nt=sum(1 for u in uq if lo<=u[1]<hi and u[3] is None)
    if c: print("%.1f-%.1f | %3d (+%d where annealing only found the truth) | %3d (%.0f%%) | %.3f | %.3f | %.3f"%(lo,hi,len(c),nt,sum(u[2]<u[3] for u in c),100*np.mean([u[2]<u[3] for u in c]),np.median([u[2] for u in c]),np.median([u[3] for u in c]),np.median([0.54*np.exp(-3.57/u[1]) for u in c])))

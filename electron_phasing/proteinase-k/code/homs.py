import gemmi,sys,numpy as np
ref=gemmi.read_structure('sv/ref.pdb'); rc=[r for r in ref[0][0] if gemmi.find_tabulated_residue(r.name).is_amino_acid()]; one=lambda rs:gemmi.one_letter_code([r.name for r in rs])
for p,ch in (('4dzt','A'),('1thm','E'),('1cse','E')):
    st=gemmi.read_structure('mod/%s.ent'%p); st.remove_hydrogens(); st.remove_alternative_conformations(); c=st[0][ch] if ch in [x.name for x in st[0]] else st[0][0]; mc=[r for r in c if gemmi.find_tabulated_residue(r.name).is_amino_acid() and r.find_atom('CA','*')]
    al=gemmi.align_string_sequences(list(one(rc)),list(one(mc)),[],gemmi.AlignmentScoring()) if 0 else gemmi.align_string_sequences([r.name for r in rc],[r.name for r in mc],[],gemmi.AlignmentScoring('b'))
    i=j=0; pr=[]
    import re
    for n,o in re.findall(r'(\d+)([MID])',al.cigar_str()):
        for _ in range(int(n)):
            if o=='M': pr.append((i,j)); i+=1;j+=1
            elif o=='I': i+=1
            else: j+=1
    A=[rc[a].find_atom('CA','*').pos for a,b in pr];B=[mc[b].find_atom('CA','*').pos for a,b in pr]
    s=gemmi.superpose_positions(A,B,[]); 
    for _ in range(12):
        d=[a.dist(gemmi.Position(s.transform.apply(b))) for a,b in zip(A,B)]; k=[q for q in range(len(d)) if d[q]<3.]; s=gemmi.superpose_positions([A[q] for q in k],[B[q] for q in k],[])
    idn=sum(rc[a].name==mc[b].name for a,b in pr); out=['CRYST1%9.3f%9.3f%9.3f%7.2f%7.2f%7.2f P 43 21 2     8\n'%ref.cell.parameters]; n=0
    for (a,b),dd in zip(pr,d):
        same=rc[a].name==mc[b].name; nm=mc[b].name if same else ('GLY' if mc[b].name=='GLY' else 'ALA')
        for at in mc[b]:
            if same or at.name in ('N','CA','C','O') or (at.name=='CB' and nm=='ALA'): 
                n+=1; x=s.transform.apply(at.pos); out.append('ATOM  %5d  %-3s %3s A%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s\n'%(n,at.name,nm,rc[a].seqid.num,x.x,x.y,x.z,1,12,at.element.name))
    open('mod/m_%s.pdb'%p,'w').writelines(out+['END\n']); print(p,'aligned',len(pr),'identical',idn,'of 279; CA within 3 A',len(k),'rmsd %.2f'%s.rmsd,'atoms',n)

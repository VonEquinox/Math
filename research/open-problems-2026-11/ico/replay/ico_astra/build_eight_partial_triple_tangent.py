from pathlib import Path
h=Path(__file__).resolve().parent;s=(h/'eight_partial_triple_caps.py').read_text();s=s.replace("V,F=build();sq=",'''V,F=build();H=[]
 L=(h/'eight_physical_mirrors.dat').read_text().splitlines()[1:]
 for l in L:
  a,b=map(int,l.split()[:2]);H.extend([set(j for j in range(30)if not (r>>j&1))for r in(a,b)])
 cdat=(h/'eight_all_external_poles.dat').read_text().splitlines();ncc=int(cdat[0].split()[0]);native={}
 for l in cdat[1:1+ncc]:
  v=list(map(int,l.split()));native[v[0]]=[set(j for j in range(30)if q>>j&1)for q in v[3:5]]
 sq=''');a=s.index('w=cent[v];s0=');b=s.index('side.append((s0,s1))',a);s=s[:a]+"s0,s1=native[v][::eps];"+s[b:];s=s.replace('tot=sum(map(len,allow))','tot=sum(map(len,allow))\n  if any(sum(not(x&w0)for x in allow)>=2 for w0 in H):continue')
s=s.replace("'eight_triple_source_status.dat'","'eight_triple_tangent_status.dat'").replace('PASS finite/ideal directed exterior-pencil','PASS native tangent/true half rank10 exterior-pencil')
(h/'eight_partial_triple_tangent.py').write_text(s)

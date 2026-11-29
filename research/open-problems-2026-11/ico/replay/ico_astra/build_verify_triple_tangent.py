from pathlib import Path
h=Path(__file__).resolve().parent;s=(h/'verify_eight_partial_triple.py').read_text();s=s.replace('V,_=build();s=','''V,F=build();half=tuple(((1<<30)-1)^int(v)for l in(h/'eight_physical_mirrors.dat').read_text().splitlines()[1:]for v in l.split()[:2]);s=''');a=s.index('w=Z[p];tags=');b=s.index('\n  allow=',a);s=s[:a]+'''w=Z[p];fin=w[3]!=O;cap=[0,0]
   for v,y in enumerate(V):
    e=diff(y,w[:3])if fin else w[:3];d=[sign(dot(co[0],e))for face,co in F.items()if v in face]
    if max(d)<=0:cap[0]|=1<<v
    if min(d)>=0:cap[1]|=1<<v
   sets.append(cap[::t])'''+s[b:];s=s.replace('adj=[0]*30','adj=[0]*30\\n  if any(sum(not(x&h)for x in allow)>=2 for h in half):continue');a=s.index('assert sorted(ps)==');b=s.index('\n',a);s=s[:a]+'''assert sorted(ps)==[(3,4,0),(3,7,2),(3,12,4),(3,13,3),(4,4,1),(4,10,2)]'''+s[b:];s=s.replace("'eight_triple_source_status.dat'","'eight_triple_tangent_status.dat'").replace('cut==21752','cut==27478').replace('8 achievable resource triples','6 achievable true tangent resource triples').replace('21,752','27,478').replace('1,721','7,447');(h/'verify_eight_triple_tangent.py').write_text(s)

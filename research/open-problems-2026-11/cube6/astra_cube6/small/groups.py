from pathlib import Path
import json,sys,csv
p=Path(__file__).resolve().parent
sys.path.insert(0,str(p.parents[1]/'astra_max_plane'))
from search_other_residues import groupgens,I
def cm(g,h):return tuple(g[i] for i in h)
def closure(gg):
 ret={I};q=[I]
 for g in q:
  for h in gg:
   y=cm(g,h)
   if y not in ret:ret.add(y);q.append(y)
 return ret
L=[]
for name,gens in groupgens():
 g=sorted(closure(gens));key=tuple(g)
 if any(v[0]==key for v in L):continue
 L.append((key,name,gens))
L.sort(key=lambda y:-len(y[0]))
with open(p/'groups.txt','w') as f:
 for i,(gg,name,gens) in enumerate(L):f.write(f'{i} {len(gg)} {len(gens)} '+' '.join(''.join(map(str,g)) for g in gens)+'\n')
(p/'group-meta.json').write_text(json.dumps({i:{'size':len(gg),'name':name,'gens':gens} for i,(gg,name,gens) in enumerate(L)}))
cl={}
for q in csv.DictReader((p.parents[1]/'astra_max_plane/orbits_n6.csv').open()):
 a=list(map(int,q['sorted_numerators'].split()));d=int(q['positive_denominator']);v=tuple(sorted(a+[2*d-sum(a)]));w=60*int(q['weight_num'])//int(q['weight_den']);cl[(d,v)]=w
with open(p/'classes.txt','w') as f:
 for (d,v),w in sorted(cl.items(),key=lambda e:-e[1]):f.write(' '.join(map(str,[d,w]+list(v)))+'\n')
print('groups',len(L),'classes',len(cl))

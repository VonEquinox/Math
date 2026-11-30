#!/usr/bin/env python3
import json,itertools,sys,hashlib
R={(tuple(x['T']),tuple(x['D']),tuple(map(tuple,x['B'])),tuple(x['mode'])):x for x in map(json.loads,open(sys.argv[1]))if 'T'in x}
C=list(itertools.combinations(range(6),3))
st=[0,0]
for f in sys.argv[2:]:
 for a in map(json.loads,open(f)):
  if not a.get('marks'):continue
  x=R[(tuple(a['T']),tuple(a['D']),tuple(map(tuple,a['B'])),tuple(a['mode']))]
  free=[i for i,d in enumerate(x['D']) if d==x['m'] and i not in x['owner']]
  P=[dict(zip(free,p))for p in itertools.permutations(free)]
  Z={tuple(map(tuple,w))for w in a['marks']};keep=[]
  for W in sorted(Z):
   orb=[tuple((j,C.index(tuple(sorted(p.get(i,i)for i in C[k]))))for j,k in W)for p in P]
   assert W in orb
   if W==min(w for w in orb if w in Z):keep.append(W)
  st[0]+=len(Z);st[1]+=len(keep);a['marks']=keep
  print(json.dumps(a,separators=(',',':')))
print(st,file=sys.stderr)

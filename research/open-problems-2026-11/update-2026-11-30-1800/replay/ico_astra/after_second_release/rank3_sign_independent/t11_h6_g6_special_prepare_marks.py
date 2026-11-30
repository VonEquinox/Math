#!/usr/bin/env python3
import argparse,itertools,json,glob,hashlib
p=argparse.ArgumentParser();p.add_argument('headers');p.add_argument('marks');p.add_argument('out');a=p.parse_args()
key=lambda x:(x['m'],tuple(x['T']),tuple(x['groups']),tuple(x['special']),x['rawH'],x['mode'])
B={key(x):x for x in map(json.loads,open(a.headers)) if 'T'in x}
T=list(itertools.combinations(range(6),3))
L=[]
for p0 in glob.glob(a.marks):
 for x in map(json.loads,open(p0)):
  if x.get('status')=='open':
   S={tuple(sorted(map(tuple,r))) for r in x['marks']}
   R=[]
   g=x['groups'];F=[i for i,x in enumerate(g) if not x]
   # Unowned labels may be freely renamed. A missing image is not used as a removal witness.
   for r in sorted(S):
    z=r
    for q in itertools.permutations(F):
     h=dict(zip(F,q));u=tuple(sorted((j,T.index(tuple(sorted(h.get(i,i) for i in T[k])))) for j,k in r))
     if u in S and u<z:z=u
    if z==r:R.append(r)
   L.extend(({**B[key(x)],'five':v} for v in R))
L.sort(key=lambda x:(key(x),x['five']))
for i,x in enumerate(L):x['cid']=i
q=json.dumps(L,separators=(',',':'))
open(a.out,'w').write(q+'\n')
print(len(L), len({key(x) for x in L}),hashlib.sha256(q.encode()).hexdigest())

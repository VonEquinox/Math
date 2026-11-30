#!/usr/bin/env python3
import argparse,json
from collections import Counter
p=argparse.ArgumentParser()
for x in ('gamma','ext','affine','stem'):p.add_argument(x)
p.add_argument('--low-only',action='store_true');a=p.parse_args()
key=lambda x:(x['m'],tuple(x['T']),tuple(x['groups']))
G={(x['m'],tuple(x['groups'])):x for x in json.load(open(a.gamma))}
E={key(x):x for x in map(json.loads,open(a.ext)) if x.get('result')=='open'}
O={(r['m'],tuple(r['groups'])):r for r in G.values()}
C=[]
for f in a.affine.split(','):
 for x in map(json.loads,open(f)):
  if x.get('status')!='ok':continue
  for q in ([[]] if a.low_only else x['remaining']):
   C.append(dict(m=x['m'],T=x['T'],groups=x['groups'],five=sorted(q)))
C=sorted(C,key=lambda x:(key(x),x['five']))
assert len({(key(x),tuple(map(tuple,x['five']))) for x in C})==len(C)
P=[]
D=set();seen=set()
for c in C:
 t=key(c);r=E[t]
 if t in seen:continue
 seen.add(t);D.add((r['m'],tuple(r['groups'])))
 F=set()
 for i,e in enumerate(r['T']):F.add((i//3,e));F.add((2+i%3,e))
 A=G[(r['m'],tuple(r['groups']))]
 P.append(dict(m=t[0],T=t[1],groups=t[2],P=None))
 # Rebuild exact variable ordering as shape driver does. Only persisted native facet file is needed.
 P[-1]['allowed']=r['allowed']
for i,c in enumerate(C):c['cid']=i
for k,v in dict(charts=C,groups={'GG':[O[q] for q in sorted(D)]},roles=P).items():
 with open(a.stem+'_'+k+'.json','w') as f:json.dump(v,f,separators=(',',':'))
print(json.dumps(dict(charts=len(C),roles=len(P),groups=len(D))))

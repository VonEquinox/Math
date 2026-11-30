#!/usr/bin/env python3
import argparse,json,collections
from t11_h6_g6_lowfive_common_shape_py import native_rows,single
p=argparse.ArgumentParser()
p.add_argument('raw');p.add_argument('chart');p.add_argument('--reverse',action='store_true');p.add_argument('--replay')
a=p.parse_args()
Raw=json.load(open(a.raw));A=native_rows(Raw)
T=[x for x in map(json.loads,open(a.chart)) if 'T' in x]
key=lambda x:(x['m'],tuple(x['T']),tuple(x['groups']))
saved={key(x):x for x in map(json.loads,open(a.replay)) if 'T' in x} if a.replay else {}
R=collections.Counter()
for r in T[::-1] if a.reverse else T:
 m=r['m'];L=[j for j in range(30) if m>>j&1];gg=[tuple(j for j in L if x>>j&1) for x in r['groups']]
 assert all(len(x)<=2 for x in gg)
 H=[j for j,_ in r['H']]
 s=single(A,L,r['T'],H,saved[key(r)] if a.replay else None,repeat=[x for x in gg if len(x)==2])
 if a.replay:assert s['result']==saved[key(r)]['result'] and s['culprits']==[tuple(q) for q in saved[key(r)]['culprits']]
 R[s['result']]+=1
 print(json.dumps(dict(m=m,groups=r['groups'],**s),separators=(',',':')),flush=True)
print(json.dumps({'summary':R},separators=(',',':')))

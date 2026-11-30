#!/usr/bin/env python3
from pathlib import Path
import glob, hashlib, collections, json
P='t11_h6_g6_lowfive_special_'
f=lambda n:json.load(open(P+n))
def read(n):
 return {x['cid']:x for path in glob.glob(P+n) for x in map(json.loads,open(path)) if 'cid' in x}
C={q['cid']:q for q in f('marked_charts.json')};assert len(C)==301
H=read('highvalue_direct_pass.log')
A=read('marked_all_native_shard?.log');B=read('marked_all_native_cold.log')
assert A.keys()==B.keys() and len(A)==148
assert all(A[k]['status']==B[k]['status'] for k in A)
Z={j for j in A if A[j]['status']=='terminal'}
L=read('last1_value_pass.log')
assert len(H)==153 and len(Z)==147 and len(L)==1
assert all(r['status']=='PASS' for D in [H,L] for r in D.values())
assert set(L)=={j for j in A if A[j]['status']=='open'}
def sigma(V):return sorted(([a,b,c,d,sorted([j,sorted(p)] for j,p in W),R] for a,b,c,d,W,R in V),key=str)
assert all(sigma(A[k]['pack'])==sigma(B[k]['pack']) for k in L)
assert set(H).isdisjoint(A) and set(H)|set(A)==set(C)
Q={'marked':len(C),'highExact':len(H),'native30':len(Z),'finalJointExact':len(L),'live':0,'finalId':sorted(L)}
print(json.dumps(Q,separators=(',',':')))

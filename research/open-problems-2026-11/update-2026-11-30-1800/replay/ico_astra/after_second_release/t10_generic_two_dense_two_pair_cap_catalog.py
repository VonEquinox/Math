"""Exact disjoint-short requirement for two actual two-column classes. Their
joint width-four section, if overlap1, forces a physical 4-cycle; the K6
underlying path cannot carry a common-divergence circulation."""
from replay_common import *
import json
from math import gcd
p=(R/'t10_four_singleton_w20_saturated.py').read_text();g={**globals()}
exec(p[p.index('def cr'):p.index('S0=[]')],g)
circs=g['circs']
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
Y=set()
for E,M in json.loads((FROZEN/'rank5_all_real_graphs.json').read_text()):
 D=defaultdict(dict)
 for j,(a,b) in enumerate(E):D[a][b]=j;D[b][a]=j
 for a,b in combinations(D,2):
  for c,d in combinations(set(D[a]).intersection(D[b]),2):Y.add(tuple(sorted((D[a][c],D[a][d],D[b][c],D[b][d]))))
assert len(Y)==60
for T in Y:
 G=Counter(v for e in T for v in K[e])
 assert sorted(G.values())==[1,1,2,2,2]
 for e in T:
  a,b=K[e];Y0={a};before=0
  while before!=len(Y0):
   before=len(Y0)
   for j in T:
    if e!=j and Y0.intersection(K[j]):Y0.update(K[j])
  assert b not in Y0
print('all 60 physical slope endpoint quadrilaterals are K6 simple paths',flush=True)
def canonical(X):
 A0=[(*x,-sum(x))for x in X]
 def prim(q):
  d=gcd(*q);return tuple(v//d for v in q)
 return min(tuple(sorted(prim(tuple(s*x[j]for j in (*u,*v)))for x in A0))for u in ((0,1),(1,0))for v in ((2,3),(3,2))for s in (-1,1))
D=set();count=0
for j in range(4):
 p=R/(f't10_generic_2dense_2pair_stage{j}'+('.log'if j==0 else '_candidates.dat'))
 for l in p.open():
  if not l.startswith('C '):continue
  r,n,*w=map(int,l.split()[1:]);Hq=w[:4];v=w[4:];assert len(v)==30 and Hq[2:]==[2,2] and 19<=n<=21
  D.add((n,canonical(list(zip(v[::3],v[1::3],v[2::3])))))
  count+=1
old=Counter();new=Counter();O0=[]
for n,X in sorted(D):
 C=list(circs(X));assert len(C)==n
 a=tuple(mask(k for k,z in enumerate(v)if z==0)for v in X)
 b=[]
 for S0 in C:
  q=15
  for j in bits(S0):q&=a[j]
  b.append(q)
 sh=[sum(bool(q>>i&1)for q in b)for i in range(4)]
 assert sh[2:]==[2,2] and min(sh[:2])>=3
 z=sum((q&12)==12 for q in b);old[n,z]+=1
 if z:continue
 new[n]+=1;O0.append((n,a,C,b,sh))
print('source chart dedup and positive short overlap',count,len(D),dict(sorted(old.items())),'remaining',dict(new),flush=True)
(R/'t10_generic_two_dense_two_pair_remaining_abstract.json').write_text(json.dumps(O0,separators=(',',':'))+'\n')

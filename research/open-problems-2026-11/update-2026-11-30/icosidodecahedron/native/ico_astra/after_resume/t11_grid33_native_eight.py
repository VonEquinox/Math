"""Try a true 3x3 calibrated array with at least 8 reachable native vertices,
all over Q(phi); nothing claimed from the numeric support upper bound alone."""
from real_rays import *
from original_eleven_cone_game import A
from collections import defaultdict
from itertools import combinations
import json
S0,_=data0();S=list(zip(*S0))
def minus(a,b):return tuple(sub(x,y)for x,y in zip(a,b))
def plus(a,b):return tuple(sumq((x,y))for x,y in zip(a,b))
def minus0(a):return tuple(neg(x)for x in a)
def ar(z):return tuple(sumq(mul((a,0),b)for a,b in zip(x,z)if a)for x in A)
D=defaultdict(list)
for a in range(30):
 for b in range(30):
  if a!=b:D[minus(S[a],S[b])].append((a,b))
def least(r):
 q=r[0]
 for a in r:
  if sign(sub(q,a))>0:q=a
 return q
for D1,P0 in D.items():
 if len(P0)<3:continue
 for F in combinations(P0,3):
  if len({i for A in F for i in A})!=6:continue
  T=[a for a,b in F];Q=[b for a,b in F];used=set(T+Q)
  for i,j in combinations(range(3),2):
   k=3-i-j
   for a,b in D[minus(S[T[i]],S[T[j]])]:
    if a in used or b in used:continue
    delta=minus(S[a],S[T[i]])
    R=[plus(S[p],delta)for p in T]
    assert R[i]==S[a] and R[j]==S[b]
    if not all(sign(x)>=0 for y in R for x in y):continue
    G=[[S[t]for t in T],[S[t]for t in Q],R]
    Y=[tuple(least([G[t][j][r]for t in range(3)])for r in range(32))for j in range(3)]
    X=[[minus(G[i][j],Y[j])for j in range(3)]for i in range(3)]
    assert all(len(set(s))==1 for s in X)and all(sign(v)>=0 for row in X for v in row[0])
    assert all(z==O for row in G for g in row for z in ar(g))
    m=[sum(z==r for r in S) for z in R]
    print('verified actual 3x3 native coverage',6+m.count(1),'old two rows',T,Q,'third exact native pair',a,b,'column positions',i,j,flush=True)
    (P/'t11_grid33_native_eight_witness.json').write_text(json.dumps({'X':[[[str(a),str(b)]for a,b in w[0]]for w in X],'Y':[[[str(a),str(b)]for a,b in w]for w in Y],'real_native_ids':[[t for t in T],[t for t in Q],[S.index(r) if r in S else None for r in R]]},separators=(',',':'))+'\n')
    raise SystemExit(0)
print('no 3x3 normalized type with eight targets in this specific additive-chord search')

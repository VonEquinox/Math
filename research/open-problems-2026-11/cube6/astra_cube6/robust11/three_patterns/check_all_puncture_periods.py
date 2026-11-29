from itertools import combinations
from pathlib import Path
from fractions import Fraction as F
from math import comb,gcd
from collections import Counter
import json,subprocess,sys
p=Path(__file__).resolve().parent
def verify(q,rows,cost,k):
 assert sum(m for c,m in rows)==cost and all(isinstance(m,int) and m>0 for c,m in rows)
 h=[sum(m for a,m in rows if sum(a[j]for j in range(6)if s>>j&1)==1)for s in range(64)]
 assert h[0]==h[q]==0 and all(z==k for s,z in enumerate(h)if s not in(0,q)),(q,h);return h
s1=[]
for s in range(1,6):
 for T in combinations(range(5),s):
  w=F(60,s*comb(5,s));assert w.denominator==1;s1.append(([int(j in T)for j in range(6)],int(w)))
verify(32,s1,137,60)
s2=[]
for s in range(1,5):
 y=F(4*(5-s),30)
 for T in combinations(range(2,6),s):
  for a in [0,-1,1]:
   w=(y/2 if a else F(1,s)-y)*60/comb(4,s);assert w.denominator==1;s2.append(([a,-a]+[int(j in T)for j in range(2,6)],int(w)))
s2.append(([1,1,0,0,0,0],20));verify(3,s2,145,60)
d=json.loads((p/'triple-period-30-native.json').read_text());assert d['k']==30 and d['hits']==verify(7,[(z[:6],m)for z,m in d['planes']],73,30)
assert gcd(137,60)==gcd(29,12)==gcd(73,30)==1
print('PASS 64 native vertices for each integral uniform construction: 137 at k=60 singleton; 145 at k=60 pair; 73 at k=30 triple. All 63 prescribed holes follow by label permutation.')

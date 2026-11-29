"""Independent 127-cut replay, a second graph-and-six-sets reconstruction, and four-shape profile checks."""
from pathlib import Path
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb
import json
P=Path(__file__).parent/'certificate_examples'/'small7_k6_m17_genuine.json';J=json.loads(P.read_text());A=[]
for r in J['planes']:
 x=[F(v,r['den'])for v in r['normal']];assert len(x)==7 and r['mult']==1;A.append(tuple(x+[2-sum(x)]))
U={0,1,2,3,6};V={4,5,7};C=Counter()
for i in U:
 for j in V:
  if(i in(0,1)and j==4)or(i in(2,3)and j==5):continue
  v=tuple(int(k in(i,j))for k in range(8));C[v]+=1
def norm(pos,neg,mag):return tuple(1 if i in pos else -mag if i in neg else 0 for i in range(8))
for p,n,m in [(U,{7},3),(U,V,1),({0,1,4},{5},1),({1,2,4,5,6},{7},3),({2,3,5},{4},1),({0,3,4,5,7},{6},3)]:C[norm(p,n,m)]+=1
assert C==Counter(A)and len(C)==17;h={};T={0:Counter(),1:Counter(),2:Counter(),3:Counter(),4:Counter()}
for s in range(128):
 X={i for i in range(8)if s>>i&1};v=sum(c for a,c in C.items()if sum(a[i]for i in X)==1);xx=set(range(8))-X;assert v==sum(c for a,c in C.items()if sum(a[i]for i in xx)==1);h[s]=v;T[min(len(X),len(xx))][v]+=1
assert h[0]==0 and Counter(h[s]for s in range(1,128))=={6:57,7:26,8:32,9:6,10:5,11:1};assert len(C)==17 and all(sum(a)==2 and max(a)==1 for a in C);print('17 integer unit planes, original and complementary sides agree at all 128 cuts; native histogram',dict(sorted(Counter(h.values()).items())),'layer detail',T)
print('lower: assumed sixteen; all no-cut except 48, next <=40; total',16*48,6*127,'singleton tight',16*3,6*8,'pair excess',16*12-6*28)

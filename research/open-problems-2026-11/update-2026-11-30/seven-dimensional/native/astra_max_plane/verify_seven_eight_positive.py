"""K4,4 native real cover (no solver), then all-type near-facet replay for forcing actual cuts."""
from collections import Counter
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations
import json,sys
P=Path(__file__).parent
T=[(1,1,1,-5),(1,-5,1,1),(1,1,-1,1),(0,1,1,-4),(-1,1,1,1),(1,-4,0,1)];L=[1,1,0,1,0,1];Q=[(x,)*4+t for x,t in zip(L,T)];G=[tuple(int(i in(a,b))for i in range(8))for a in range(4)for b in range(4,8)];A=G+Q;J=json.loads((P/'certificate_examples/small7_k8_m22_genuine.json').read_text());B=[]
for r in J['planes']:
 assert r['den']==1 and r['mult']==1;v=tuple(r['normal']);B.append(v+(2-sum(v),))
assert Counter(A)==Counter(B)and all(sum(a)==2 and max(a)==1 for a in A)
counts=Counter();minv=100
for k in range(5):
 for s in combinations(range(8),k):
  if k==4 and 7 in s:continue
  h=sum(sum(a[i]for i in s)==1 for a in A);counts[h]+=1
  if not s:assert h==0;continue
  g=sum(sum(a[i]for i in s)==1 for a in G);b=h-g;minv=min(minv,h)
  if k==1:assert g==4==b
  elif k==2 and min(s)<4<=max(s):assert g==6 and b==2
  else:assert g>=8
assert minv==8 and counts=={0:1,8:75,9:14,10:13,11:8,12:12,13:2,14:2,16:1};print('22 true unit planes reconstructed from K4,4 + 6 rows. Native multiset and all 128 splits:',dict(sorted(counts.items())))
w=(660,5,184,243);cap=8820;wc=lambda q:sum(x*y for x,y in zip(q,w));q=(8,28,56,35);ex=22*cap-8*wc(q);assert ex==208
near=set()
for l in Path(sys.argv[1]if len(sys.argv)>1 else P/'verification_logs/seven_17_native_types.txt').read_text().splitlines():
 s=tuple(map(int,l.split()[:4]));assert wc(s)<=cap
 if wc(s)>=cap-ex:assert wc(s)==cap;near.add(s)
assert near=={(6,0,0,20),(5,0,30,0),(3,12,21,12),(0,6,24,18)}and wc((1,6,15,10))<cap-ex
assert not any((ex-184*j)%5==0 for j in range(ex//184+1));print('21-fold capacity exclusion ratio',F(8*wc(q),cap),'; true noncut 22-fold impossible, excess=208 not representable')

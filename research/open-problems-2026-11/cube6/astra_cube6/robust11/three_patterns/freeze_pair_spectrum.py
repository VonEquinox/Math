"""Discover minimal currently certified representatives, using only original-coordinate validated hyperplanes and additive composition."""
from pathlib import Path
from collections import Counter
from fractions import Fraction as F
from math import comb
from itertools import combinations as cb
import json,sys
p=Path(__file__).resolve().parent;strict='strict' in sys.argv;out=p/('strict_spectrum_release' if strict else 'spectrum_release');out.mkdir(exist_ok=True);B={};v=[i for i in range(1,64)if i!=3]
def native(k,c,src):
 if k>120:return
 assert all(len(x)==7 and sum(x)==2 and min(m for m in c.values())>0 for x in c)
 y=[sum(m for x,m in c.items() if sum(x[i]for i in range(6)if s>>i&1)==1)for s in range(64)]
 assert y[0]==0 and min(y[s]for s in v)>=k
 if strict and y[3]:return
 m=sum(c.values());old=B.get(k)
 if old is None or (m, len(c))<(old[0],len(old[1])):B[k]=(m,c,str(src))
def loose(c):return Counter(tuple(x)for x in c)
for path in list((p/'positive_spectrum').glob('k*.json'))+list((p/'strict_spectrum').glob('k*.json'))+list(p.glob('pair-free-k*.json')):
 d=json.loads(path.read_text());native(d['k'],loose(d['rows']),path.name)
for path in list((p.parents[1]/'upper_bridge').glob('k*.json'))+list((p.parents[1]/'small').glob('upper-*-weight1.json')):
 k=int(path.stem[1:])if path.stem[0]=='k' else int(path.stem.split('-')[1]);d=json.loads(path.read_text());native(k,{tuple(1-int(i)for i in c):m for c,m in d.items()},path.name)
d=json.loads((p/'actual28'/'cover28-h0.json').read_text());native(11,loose(d['rows']),'eleven explicit')
native(1,loose([[1,1,0,0,0,0,0]]+[[int(i==j) if i<6 else 1 for i in range(7)]for j in range(2,6)]),'five cutting components')
P=Counter()
for j in range(1,5):
 y=F(4*(5-j),30)
 for t in cb(range(2,6),j):
  for a in [-1,0,1]:
   c=[a,-a]+[int(i in t)for i in range(2,6)];c+=[2-sum(c)];n=(y/2 if a else F(1,j)-y)*60/comb(4,j);assert n.denominator==1;P[tuple(c)]+=int(n)
P[(1,1,0,0,0,0,0)]+=20;native(60,P,'uniform 60')
def H(k):
 if not k:return 0
 u=(29*k+11)//12;R=60*u-145*k;return u+int(R in(0,5) and not(k%60==0 if R==0 else k%60==55))
V=[(0,[])];kept={}
for k in range(1,201):
 z=min(((V[k-j][0]+r,V[k-j][1]+[j])for j,(r,c,src)in kept.items()if k>=j),default=(999999,[]))
 if k in B and B[k][0]<z[0]:
  kept[k]=B[k];z=(B[k][0],[k])
 V.append(z);assert z[0]>=H(k)
assert 60 in B and B[60][0]==145
for t in range(1,141):
 if all(V[k][0]==H(k)for k in range(t,t+60)):break
else:raise AssertionError
A={a for k in range(t,t+60)for a in V[k][1]}|{60};side=[k for k in range(1,t)if V[k][0]==H(k)]
for k in side:A.update(V[k][1])
def fmt(k):
 m,cc,src=(kept[k]if k in kept else B[k]);return dict(k=k,m=m,origin=src,hyperplanes=[[list(c),x]for c,x in sorted(cc.items())])
d=dict(strict=strict,formula='ceil(29k/12)+1 only at k%60 in {7,12,19,24,31,36,43,48}',sufficient_threshold=t,not_verified_equal_to_formula_smaller=[k for k in range(1,t)if k not in side],certified_smaller=side,blocks=[fmt(k)for k in sorted(A)],positive_formulas={str(k):V[k][1]for k in list(range(t,t+60))+side})
(out/'certificates.json').write_text(json.dumps(d,separators=(',',':')));print('NATIVE CHECKED',len(B),'distinct base k, theorem for all k>=',t,'additive blocks',len(A),'certified smaller',side,'no claim about remaining smaller',d['not_verified_equal_to_formula_smaller'])

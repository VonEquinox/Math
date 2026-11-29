"""Literal certificate re-check: exact Fraction field math, no projective search."""
from real_rays import data0,H,P
from original_eleven_cone_game import A
from fractions import Fraction as F
import json,sys
pure='--pure' in sys.argv[1:]
D=json.loads((P/('t11_grid33_exact_pure_nine_witness.json' if pure else 't11_grid33_exact_nine_witness.json')).read_text())
Z=(F(0),F(0));conv=lambda z:tuple(map(F,z))
def add(a,b):return a[0]+b[0],a[1]+b[1]
def minus(a,b):return a[0]-b[0],a[1]-b[1]
def mul(a,b):
 s,t=a;r,u=b;return s*r+t*u,s*u+t*r+t*u
def sign(x):
 a,b=x;s=2*a+b
 if not b:return (s>0)-(s<0)
 if s*b>=0:return (b>0)-(b<0)
 if s>0:return (s*s>5*b*b)-(s*s<5*b*b)
 return (5*b*b>s*s)-(5*b*b<s*s)
def dot(a,b):
 q=Z
 for x,y in zip(a,b):q=add(q,mul(x,y))
 return q
v=list(zip(*data0()[0]));S=D['columns'];U=[list(map(conv,x))for x in D['X']];W=[list(map(conv,x))for x in D['Y']];h=[list(map(conv,r))for r in D['scales']] if pure else [[conv(x)]*3 for x in D['scales']];t=list(map(conv,D['residual']));assert len(set(sum(S,[])))==9
for i,a in enumerate(U):
 assert len(a)==32 and all(sign(x)>=0 for x in a)
 for j,b in enumerate(W):
  assert len(b)==32 and all(sign(x)>=0 for x in b)
  assert sign(h[i][j])>0 and all(add(x,y)==mul(z,h[i][j])for x,y,z in zip(a,b,v[S[i][j]]))
for a in U:assert [dot([(F(x),F(0))for x in t0],a)for t0 in A]==t
for b in W:assert [dot([(F(x),F(0))for x in t0],b)for t0 in A]==[minus(Z,z)for z in t]
assert any(x!=Z for x in t)
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge'];J=sum(S,[]);bridges=[]
for e in J:
 a,b=K[e];R={a}
 while True:
  V=set(R)
  for j in J:
   if j!=e and set(K[j])&R:V.update(K[j])
  if V==R:break
  R=V
 if b not in R:bridges.append(e)
if pure:assert not bridges
print('PASS signed exact Q(phi) nine calibrated natives, nonzero source calibration, raw identities',3*3*32,'row residual identities',6*30,'pure-flow bridge warning',bridges)

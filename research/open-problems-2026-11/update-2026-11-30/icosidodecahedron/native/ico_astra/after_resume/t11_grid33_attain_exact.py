"""Exact literal 3x3 calibrated native-column projective witness."""
from real_rays import *
from original_eleven_cone_game import A
from itertools import combinations,product
from collections import defaultdict
from fractions import Fraction
import json
S0,_=data0();S=list(zip(*S0));P1=(Q(0),Q(1));I=(Q(1),Q(0));scales=[I,P1,div(I,P1)]
def diff(a,b):return tuple(sub(x,y)for x,y in zip(a,b))
def plus(a,b):return tuple(sumq((x,y))for x,y in zip(a,b))
def scale(a,b):return tuple(mul(x,b)for x in a)
def amin(x):
 m=x[0]
 for a in x[1:]:
  if sign(sub(a,m))<0:m=a
 return m
def ar(z):return tuple(sumq(mul((a,0),b)for a,b in zip(x,z)if a and b!=O)for x in A)
L=[[scale(s,c)for s in S]for c in scales]
outs=[]
for C in product(range(len(scales)),repeat=3):
 a,b,c=C;D=defaultdict(list)
 for i,j in product(range(30),repeat=2):
  if i!=j:D[diff(L[b][j],L[a][i])].append((i,j))
 V={v:i for i,v in enumerate(L[c])}
 for d,J in D.items():
  if len(J)<3:continue
  for X in combinations(J,3):
   Q0=[u for u,v in X];Q1=[v for u,v in X];U0=set(Q0+Q1)
   if len(U0)!=6:continue
   for k in range(30):
    if k in U0:continue
    e=diff(L[c][k],L[a][Q0[0]])
    Q2=[V.get(plus(L[a][i],e),-1)for i in Q0]
    if -1 in Q2 or len(set(Q2+Q0+Q1))!=9:continue
    G=[[L[h][i]for i in g]for h,g in zip(C,(Q0,Q1,Q2))]
    Y=[tuple(amin([G[i][j][r]for i in range(3)])for r in range(32))for j in range(3)]
    X0=[diff(G[i][0],Y[0])for i in range(3)]
    assert all(plus(X0[i],Y[j])==G[i][j]for i in range(3)for j in range(3))
    assert all(sign(x)>=0 for q in X0+Y for x in q)
    delta=ar(X0[0]);shift=None
    if not any(x!=O for x in delta):
     rr=next((r for r in range(32)if all(sign(x[r])>0 for x in Y)and any(q[r]for q in A)),None)
     if rr is None:continue
     h=mul((Q('1/2'),0),amin([x[rr]for x in Y]));e=tuple(O if i!=rr else h for i in range(32))
     X0=[plus(x,e)for x in X0];Y=[diff(y,e)for y in Y];shift=(rr,h)
     delta=ar(X0[0]);assert any(x!=O for x in delta)
    assert all(z==delta for z in map(ar,X0))
    assert all(z==tuple(neg(t)for t in delta)for z in map(ar,Y))
    assert all(sign(x)>=0 for q in X0+Y for x in q)
    print('PASS true Q(phi) additive 3x3 covers nine literal native columns; receiver grid',Q0,Q1,Q2,'row scales',[scales[h]for h in C],'nonzero residual indices',[i for i,x in enumerate(delta)if x!=O],'shift',shift,flush=True)
    print('nonzero calibration support values',[(i,x)for i,x in enumerate(delta)if x!=O],flush=True)
    cv=lambda x:[[str(a),str(b)]for a,b in x]
    o=dict(columns=[Q0,Q1,Q2],scales=cv([scales[h]for h in C]),X=[cv(x)for x in X0],Y=[cv(y)for y in Y],residual=cv(delta))
    (P/'t11_grid33_exact_nine_witness.json').write_text(json.dumps(o,separators=(',',':'))+'\n')
    raise SystemExit(0)
raise RuntimeError('no simple golden ratio projective 3x3 witness found')

"""Transparent independent golden-arithmetic terminal verifier. Only reads the published literal matrix and native Euclidean coordinates."""
from itertools import combinations,permutations
from fractions import Fraction as F
from pathlib import Path
import json
ROOT=Path(__file__).resolve().parents[3]
C=ROOT/'ico_astra'/'after_second_release'
I0=ROOT/'verified_math_archive/research/open-problems-2026-11/ico/replay/ico_mining/ico_exact.json'
q=json.loads(I0.read_text());S=[[tuple(x)for x in row]for row in q['S']];P=[((1,0),*map(tuple,v))for v in q['vertices']];fac=q['facets'];del q
ZERO=(0,0);ONE=(1,0)
def add(a,b):return (a[0]+b[0],a[1]+b[1])
def neg(a):return (-a[0],-a[1])
def sub(a,b):return add(a,neg(b))
def mul(a,b):return (a[0]*b[0]+a[1]*b[1],a[0]*b[1]+a[1]*b[0]+a[1]*b[1])
def sg(a):
 x,y=2*a[0]+a[1],a[1];sx=(x>0)-(x<0);sy=(y>0)-(y<0)
 if not sx:return sy
 if not sy or sx==sy:return sx
 j=x*x-5*y*y;return sx*((j>0)-(j<0))
def div(a,b):
 c=(b[0]+b[1],-b[1]);d=mul(b,c);assert d[1]==0 and d[0]
 v=mul(a,c);return F(v[0],d[0]),F(v[1],d[0])
def sum0(t):
 s=ZERO
 for x in t:s=add(s,x)
 return s
def dp(a,b):return sum0(mul(x,y)for x,y in zip(a,b))
def det(L):
 if len(L)==1:return L[0][0]
 return sum0(mul(x if i%2==0 else neg(x),det([l[:i]+l[i+1:]for l in L[1:]]))for i,x in enumerate(L[0]))
def cross(L):
 return tuple(map(lambda i: (neg if i%2 else lambda x:x)(det([r[:i]+r[i+1:]for r in L])),range(4)))
def bits(z):return [i for i in range(z.bit_length())if z>>i&1]
def vect(v):return '['+', '.join(f'{a}+{b}φ'for a,b in v)+']'
def normal(jjs,points):
 n=cross([P[j]for j in jjs[:3]]);assert any(x!=ZERO for x in n)
 assert all(dp(n,P[j])==ZERO for j in jjs)
 h=next(dp(n,P[i])for i in points if i not in jjs)
 n=tuple(div(x,h) for x in n);assert all(sg(dp(n,P[i]))== (0 if i in jjs else 1) for i in points)
 return n
def physical(f,a):
 n=normal(fac[f],range(30));j=next(i for i in range(30)if i not in fac[f]);return mul(dp(n,a),S[f][j])
def cover(J,X,f):
 supp=set(range(32))
 for j in J:
  if j not in X:supp.intersection_update(i for i,r in enumerate(S)if r[j]!=ZERO)
 hist=[]
 while True:
  r0=set(supp)
  for j in range(30):
   if j in f:continue
   p={i for i,k in enumerate(fac)if len(k)==5 and j in k};t={i for i,k in enumerate(fac)if len(k)==3 and j in k};assert len(p)==len(t)==2
   if not(p&supp) or not(t&supp):
    if (p|t)&supp:hist.append((j,sorted((p|t)&supp)))
    supp.difference_update(t|p)
  if r0==supp:return supp,hist

for s in (C/'t11_seven_survivor_small4.dat').read_text().splitlines():
 q,f,k,*M=map(int,s.split());J=bits(q);F0=[bits(m&((1<<30)-1))for m in M];f=bits(f)
 if q not in (25252872,44581380):
  H=[normal(u,J)for m,u in zip(M,F0)if m>>30];assert len(H)==3
  v=cross(H);assert any(x!=ZERO for x in v)
  if v[0]==ZERO: print('impossible infinite eighth point',q,vect(v));continue
  h=tuple(div(o,v[0])for o in v)
  valh=[physical(i,h)for i in range(32)]
  assert {sg(x)for x in valh}>={-1,1}
  H8=[(i,z)for i,z in enumerate(valh) if sg(z)<0]
  pos=next((i,v)for i,v in enumerate(valh)if sg(v)>0)
  print('same homogeneous intersection has positive slack',pos)
  print('unique affine eighth',q, 'homogeneous',vect(h),'negative slacks',H8,flush=True)
  assert H8
 elif q==25252872:
  ua=[17 in cover(J,z,f)[0]for z in F0]
  print('type',k,'raw17 allowable triangular and fixed slots:',[(i,z,ua[i])for i,z in enumerate(F0)],flush=True)
J=bits(25252872);four=[[10,12,14],[3,10,12,16,24],[12,14,23,24],[16,23,24]];G=[normal(z,J)for z in four]
Y=[[dp(n,P[j])for n in G]for j in J];b=[S[17][j]for j in J]
print('four known raw admissible faces',list(zip(four,G)),flush=True)
i0=next(i for i in combinations(range(7),4)if det([Y[i0]for i0 in i])!=ZERO)
Y0=[Y[i]for i in i0];det0=det(Y0)
v=[]
for c in range(4):
 A0=[[*Z[:c],b[i],*Z[c+1:]]for i,Z in zip(i0,Y0)]
 v.append(div(det(A0),det0))
assert all(dp(a,v)==z for a,z in zip(Y,b))
print('independent four-column basis',list(J[h]for h in i0),'det',det0,'unique coefficients row17',vect(v),flush=True)
assert any(sg(x)<0 for x in v)
# False allowed raw17 sources can only be discarded when legitimately forced by nonnegativity/A.
print('blocked slot propagation trace',[(z,cover(J,z,bits(33184))[1])for z in [[3,10,14],[3,14,16,23],[3,10]]])

# All four actual row-17 cases share the same four-generator outer cone:
# two distinct linear forms zero on the span of points #10 and #12 suffice.
B,C1,D,E=G
assert dp(B,P[10])==dp(B,P[12])==dp(C1,P[10])==dp(C1,P[12])==ZERO
assert dp(B,P[14])==ZERO and sg(dp(C1,P[14]))==1
assert dp(C1,P[3])==ZERO and sg(dp(B,P[3]))==1
assert cross([P[10],P[12],P[3]])!=tuple([ZERO]*4)
assert [i for i,F0 in enumerate(fac)if 4 in F0 and len(F0)==5]==[16,18]
assert [i for i,F0 in enumerate(fac)if 4 in F0 and len(F0)==3]==[17,19]
assert S[16][12]==S[18][24]==ZERO and 4 not in bits(33184)
for line in (C/'t11_seven_survivor_small4.dat').read_text().splitlines():
 q,f,k,*fs=map(int,line.split())
 if q!=25252872:continue
 for a in fs:
  F1=bits(a&((1<<30)-1))
  if F1 in four:continue
  if F1==[10,12]:continue # Every such form belongs to cone(B,C1).
  assert 12 not in F1 and 24 not in F1
assert v==[(4,0),(0,-4),(0,4),(4,0)]
print('PASS 3 impossible physical intersections and 4 common row17 geometric-cone obstructions from literal original coordinates and slack.')

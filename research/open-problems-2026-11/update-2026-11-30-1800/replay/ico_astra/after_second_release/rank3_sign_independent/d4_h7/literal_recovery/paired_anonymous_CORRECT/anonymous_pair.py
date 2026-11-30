#!/usr/bin/env python3
"""Paired D6 actual raw trace incidence relaxation, no target symmetry assumptions."""
from argparse import ArgumentParser
from pathlib import Path
from itertools import combinations
from collections import defaultdict
from functools import lru_cache
import json
p=ArgumentParser();p.add_argument('root');p.add_argument('case',type=int);p.add_argument('out');a=p.parse_args();p=Path(a.root)
A=list(map(int,(p/'original_remaining_shapes.dat').read_text().splitlines()[a.case].split()[1:]))
dA,B=json.loads((p/'gauge_second.json').read_text())[a.case]
sign0,sign1,side=json.loads((p/'actual_raw_modes.json').read_text())[a.case]
d0,d1=(1<<4)|(1<<10),(1<<5)|(1<<9)
dB=d0^d1^dA
assert dA in (d0,d1) and all(m&dA!=dA for m in A) and all(m&dB!=dB for m in B)
x=max(sign0,sign1);y=15^x;same=(sign0>0 and sign1>0)
def allow(m):return m&x!=x and (m&y!=y or not same and m==y)
A=tuple(m for m in A if allow(m));B=tuple(m for m in B if allow(m))
# Strong exact directional shift when direct shifted support is already primitive.
def reach(x,y):
 if x&dB!=dB:return x==y
 if y&~(x|dA)or not y&dA&~x:return False
 return (x.bit_count()>3 and (x&(dA|dB)).bit_count()<3)or (((x&~dB)|dA)&~y)==0
C=[];n=1;one=1;C.append((one,))
def var():
 global n
 n+=1;return n
def add(*q):
 if one not in q:C.append(tuple(x for x in q if x!=-one))
@lru_cache(None)
def orc(q):
 if not q:return -one
 if len(q)==1:return q[0]
 z=var();add(-z,*q)
 for x in q:add(-x,z)
 return z
def o(L):
 t=set(L)
 if one in t:return one
 t.discard(-one);return orc(tuple(sorted(t)))
def andf(L):return -o([-x for x in L])
@lru_cache(None)
def cnt(L,k):
 if k<=0:return one
 if len(L)<k:return -one
 r=[one]+[-one]*k
 for x in L:r=[one]+[o([r[i],andf([x,r[i-1]])])for i in range(1,k+1)]
 return r[k]
def c(L,k):return cnt(tuple(sorted(L)),k)
def eq(L,k,if_=one): add(-if_,c(L,k));add(-if_,-c(L,k+1))
def am1(L):
 if len(L)>1:add(-c(L,2))
def mset(Z):return sum(1<<i for i in Z)
def act(L,m):return [t for i,t in enumerate(L)if m>>i&1]
arc={};au=[[]for a in A];bu=[[]for b in B]
for i,a0 in enumerate(A):
 for j,b0 in enumerate(B):
  if reach(a0,b0):
   z=var();arc[i,j]=z;au[i].append(z);bu[j].append(z)
UA=list(map(o,au));UB=list(map(o,bu))
for L in au+bu:am1(L)
eq(UA,30);eq(UB,30)
def sh(m):return m.bit_count()<=3 and m&d0!=d0 and m&d1!=d1
add(c([z for (i,j),z in arc.items()if sh(A[i])and sh(B[j])],11))
for L,F in [(A,UA),(B,UB)]:
 for k in range(11):add(c([x for m,x in zip(L,F)if m>>k&1],2))
 for d in (d0,d1):add(c([x for m,x in zip(L,F)if m&d],4))
 for d in ([x,y]if same else [x]):add(-c([t for m,t in zip(L,F)if m&d],22))
 add(-c([t for m,t in zip(L,F)if not m&63],3))
 def group(m):return m&~63
 for r in sorted({group(m)for m in L if group(m).bit_count()==3}):
  J=[x for m,x in zip(L,F)if group(m)==r];add(-c(J,7))
  if r in L:
   only=F[L.index(r)]
   for z in J:
    if z!=only:add(-only,-z)
for i,m in enumerate(A):
 if m in B:
  j=B.index(m);add(-UA[i],-UB[j],arc.get((i,j),-one))
TA={0:list(),1:list()};body=[]
marks=[4,5,9,10];seen=set()
for h in range(1,2048):
 if h.bit_count()>5:continue
 z=(sum(1<<i for i,j in enumerate(marks)if not h>>j&1))
 if z.bit_count()in (2,3)and (z.bit_count()!=2 or z in (6,9)):continue
 x0=mset(i for i,m in enumerate(A)if not m&h);y0=mset(i for i,m in enumerate(B)if not m&h)
 for role,s in enumerate((3,5)):
  if not (s<=x0.bit_count()<=s+len(A)-30 and s<=y0.bit_count()<=s+len(B)-30):continue
  ht=(role,x0,y0)
  if ht in seen:continue
  seen.add(ht);q=var();TA[role].append(q);body.append((role,x0,y0,q))
  eq(act(UA,x0),s,q);eq(act(UB,y0),s,q)
  for (i,j),v in arc.items():
   if (x0>>i&1)!=(y0>>j&1):add(-q,-v)
eq(TA[0],20);eq(TA[1],12)
for i,h in enumerate(A):
 for d in (0,1):eq([q for r,x,y,q in body if r==d and x>>i&1],2,UA[i])
for (s,x,k,q),(t,y,l,r) in combinations(body,2):
 M=act(UA,x&y)
 if s==t:add(-q,-r,-c(M,2))
 else:add(-q,-r,-c(M,3));add(-q,-r,-c(M,1),c(M,2))
with open(a.out,'w')as f:
 print('p cnf',n,len(C),file=f)
 for g in C:print(*g,0,file=f)
print(a.case,len(A),len(B),len(arc),n,len(C),flush=True)

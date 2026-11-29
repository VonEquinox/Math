"""Exact double-unit lattice, and a finite short h=0 branch elimination. Certificate uses only integer characteristic columns, rational HNF, and explicit 62-vector equality."""
import numpy as np,sympy as sp,itertools as it
from pathlib import Path
from collections import Counter
from sympy.matrices.normalforms import hermite_normal_form
p=Path(__file__).resolve().parent;V=[s for s in range(64)if s not in(0,3)];x=np.array([[(s>>i)&1 for i in range(6)]for s in range(64)],int);w=lambda s:(0,10,2,1)[min(s.bit_count(),7-s.bit_count())];u=np.array([w(s)for s in range(64)]);v=np.array([w(s^3)for s in range(64)]);ss=set()
for row in(p.parents[2]/'astra_clifton4/real_orbits6.tsv').read_text().splitlines():
 d,*c,mask=map(int,row.split());ss.add((d,tuple(sorted(c+[2*d-sum(c)]))))
assert len(ss)==243
rows=[];vec=[];loss=[];sh=Counter();shapes={};typ=[]
for d,c in sorted(ss):
 if 60-u@(x@c[:6]==d)>25:continue
 for a in sorted(set(it.permutations(c))):
  mask=(x@a[:6]==d).astype('int64')
  if mask[3]:continue
  l,m=60-u@mask,60-v@mask
  if max(l,m)>25:continue
  loss.append((l,m));rows.append((d,a));vec.append(mask[V]);sh[l,m]+=1;k=(d,tuple(sorted(a[:2])),tuple(sorted(a[2:])));typ.append(k)
assert len(rows)==2296
D=np.array(vec,dtype=np.int64).T;d0=np.flatnonzero([s==(0,0) for s in loss]);M=sp.Matrix(D[:,d0].tolist());H=hermite_normal_form(M);ids=list(H.T.rref()[1]);U=H[ids,:];C=U.inv();assert H.shape==(62,60) and sp.ilcm(*[t.q for t in C])==60 and sp.factorint(abs(U.det()))=={2:17,3:1,5:6};K=np.array(60*C,dtype=np.int64);F=H*C
assert all(t.q==1 for t in F);F=np.array(F,dtype=np.int64)
def sig(y):
 raw=np.array(y,dtype=np.int64)
 if not np.array_equal(F@raw[ids],raw):return False
 return not np.any(K@raw[ids]%60)
assert all(sig(D[:,i])for i in d0)
# Excluding poles 0 and q, both anchor harmonic charge exact. Two planes nonunit for both anchors must be a pair of 12,12 rows; one remaining positive charge at a (1,1)-vertex.
b=[h for h,l in enumerate(loss)if l==(12,12)];t=[i for i,s in enumerate(V)if w(s)==w(s^3)==1]
N=0;good=0
for i,j in it.combinations_with_replacement(b,2):
 y=np.full(62,11)-D[:,i]-D[:,j]
 for k in t:
  y[k]+=1;N+=1;good+=sig(y);y[k]-=1
print('all admissible true h=0 traces',len(rows),'double units',len(d0),'unilateral',sum((l==0)!=(r==0) for l,r in loss),'bilateral',sum(l>0 and r>0 for l,r in loss))
print('rational rank 60 inside 62, integral saturated projection, column lattice index',2**17*3*5**6,'exponent 60, HNF checked. two bilateral sheets',len(b),'permitted surplus marks',len(t),'marked candidate triples',N,'lattice survivors',good,flush=True)
# Single bilateral with very little remaining charge, up to threshold on the first AND second slacks.
b2=sorted({typ[i]:i for i,l in enumerate(loss)if min(l)>0 and min(l)>=21}.values());raw=0;good2=0;cuts=Counter()
for i in b2:
 l,m=loss[i];y=np.full(62,11)-D[:,i];E=[];rem=0;loc=0
 def f(j,v0,v1):
  global rem,loc
  if not(v0 or v1):
   rem+=1;loc+=sig(y);return
  if not v0 or not v1:return
  for k in range(j,62):
   s=V[k];a=w(s);b=w(s^3)
   if a<=v0 and b<=v1:y[k]+=1;f(k,v0-a,v1-b);y[k]-=1
 f(0,25-l,25-m);raw+=rem;good2+=loc;cuts[l,m]+=(loc==0)
 print('single',l,m,typ[i],rem,loc,flush=True)
print('single min bilateral loss>=21:',len(b2),'orbits, labelled complement multisets per representative',raw,'integral-lattice survivors',good2,'fully excluded fixed orbits',dict(cuts))

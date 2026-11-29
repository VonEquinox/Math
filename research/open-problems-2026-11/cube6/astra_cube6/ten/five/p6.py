"""Classify exact-six-cut 24-plane tenfold covers in 5D: required fourth and sixth spectrum; integer tournament completions."""
from itertools import combinations
from collections import Counter
from scipy.optimize import milp,LinearConstraint,Bounds
import scipy.sparse as ss,numpy as np
E=list(combinations(range(6),2));F=list(combinations(range(6),4));f0=F[0]
C=[(s,i)for s in F for i in s];d=np.array([1+(s==f0)for s in F]+[2+int(set(e)<=set(f0))for e in E]);A=np.array([[int(s==t) for t,i in C]+[0]*15 for s in F]+[[int(i in e and set(e)<=set(t))for t,i in C]+[-2*(a==e)for a in E]for e in E]);H=milp(np.zeros(75),integrality=np.ones(75),constraints=LinearConstraint(ss.csc_matrix(A),d,d),bounds=Bounds(0,6),options={'time_limit':20})
print(H.message);assert H.x is not None;x=np.rint(H.x).astype(int);assert np.array_equal(A@x,d)
V=list(range(1,32));verts=[set(i for i in range(6) if v>>i&1) for v in V];
def mask(a):return sum(1<<(v-1) for v,S in zip(V,verts) if sum(a[i]for i in S)==1)
# 12-hit negatives from (1,1,1,-1,0,0); positive from (1/2,1/2,1/2,1/2,0,0) has only pairs among four.
S=[]
S.append(sum(1<<(v-1) for v,L in zip(V,verts)if len(L)==3))
S.append(sum(1<<(v-1) for v,L in zip(V,verts)if len(L&set(f0))==2))
for y,(t,i)in zip(x,C):S += [mask([(-1 if j==i else 1) if j in t else 0 for j in range(6)])]*y
for y,e in zip(x[60:],E):S += [mask([int(j in e)for j in range(6)])]*y
co=[sum(h>>(v-1)&1 for h in S) for v in V];print(len(S),Counter(co),Counter(h.bit_count() for h in S),S);assert Counter(co)=={10:31} and len(S)==24;import json;json.dump(S,open('five-24-10-6cuts.json','w'))

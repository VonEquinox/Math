"""Numerical input in the t=6 exclusion: exact rank of every 7-canonical-ray
selection is >=5 (integral minor nonzero modulo 251 suffices). Independent
quotient count also recovers that all six-direction 8-vertex families have
no opposite pair, without any assumption on general position."""
from native_graph_disconnected_k2_types import *
from native_graph_k5_planar_truecircuits import rec,cir
from itertools import combinations
from collections import Counter
R,V=getray(0);R=[u for u,v in zip(R,V)if v]
def rk(I,p=251):
 a=[R[i].copy()for i in I];n=len(a);v=0
 for j in range(32):
  k=next((k for k in range(v,n)if a[k][j]%p),None)
  if k is None:continue
  a[v],a[k]=a[k],a[v];q=pow(a[v][j]%p,-1,p);row=[x*q%p for x in a[v]];a[v]=row
  for k in range(v+1,n):
   x=a[k][j]%p
   if x:a[k]=[(y-x*t)%p for y,t in zip(a[k],row)]
  v+=1
  if v==n:break
 return v
D=Counter(rk(I)for I in combinations(range(12),7));assert D=={5:120,6:480,7:192};print('792 exact source seven-sets modular rank histogram',D,flush=True)
z=Counter()
for n in range(2,7):
 for C in rec(n,6):
  v=cir(C)
  if v>=7:z[v,any(a*b for a,b in C)]+=1
assert max(v for v,h in z)==8 and not z[8,True]and z[8,False];print('full signed rank-two six-source chart (including all degeneracies) #positive circuits,any opposite: raw ordered charts',dict(z),flush=True)
print('PASS no t=6. Every putative width-eleven true physical factorization has >=7 uncalibrated labels and >=26 native columns each supplied by >=2 uncalibrated labels. No global width conclusion.',flush=True)

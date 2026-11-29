"""Actual raw physical rows, not endpoint support abstractions."""
from real_rays import *
from original_eleven_cone_game import A
from itertools import combinations
from collections import Counter
from math import gcd
import json
GS=json.loads((P/'rank5_all_real_graph_zeros.json').read_text())
ZB={}
for E,Z,inf in GS:
 if inf[0][-1] in (20,22):ZB.setdefault(tuple(map(tuple,E)),[]).append(tuple(Z))
assert len(ZB)==18,Counter(tuple(map(tuple,E))for E,Z,g in GS if g[0][-1] in (20,22))
A=tuple(tuple(map(int,x))for x in A); assert len(A)==30 and all(sum(abs(x)for x in r)==4 for r in A)
K6=tuple(map(tuple,json.loads((H/'ten_nine/k6Native.json').read_text())['edge']))
assert set(K6)=={(i,j)for i in range(6)for j in range(6)if i!=j}
assert all(sum(((a==v)-(b==v))*A[j][i]for j,(a,b)in enumerate(K6))==0 for v in range(6)for i in range(32))
@lru_cache(None)
def rk(R,J):
 C=tuple(i for i in range(32)if R>>i&1);B=[]
 for e in range(30):
  if J>>e&1:
   r=[A[e][i]for i in C]
   for j,s in B:
    if r[j]:
     a=s[j];b=r[j];r=[a*x-b*y for x,y in zip(r,s)];d=gcd(*r)
     if d:r=[v//d for v in r]
   nz=next((j for j,v in enumerate(r)if v),None)
   if nz is not None:B.append((nz,tuple(r)))
 return len(B)
ALL=(1<<30)-1;RALL=(1<<32)-1
if __name__=='__main__':
 Q=json.loads((P/'t10_rank3_m7_refined.json').read_text())
 T=Counter();F=Counter();out=[]
 for w,E,X,Y,b,J,z in Q:
  a,p,gr,ax=z;E=tuple(map(tuple,E));J=tuple(J);K=tuple(x for x in X if x!=b and x not in J)
  fail=sum(1<<j for j in Y);M=ALL^fail
  for Z in ZB[E]:
   d={};r={}
   for v in X:
    r[v]=RALL^Z[v];d[v]=M|sum(1<<j for j in Y if v in E[j])
   v=next((v for v in J if rk(r[v],ALL)-rk(r[v],d[v])<1),None)
   if v is not None:T[w,'pair image deficient']+=1;continue
   v=next((v for v in K if rk(r[v],ALL)-rk(r[v],d[v])<2),None)
   if v is not None:T[w,'triple image deficient']+=1;continue
   for aa in a:
    I=[J[j]for j in aa];D=r[I[0]];F0=d[I[0]]
    for v in I[1:]:D&=r[v];F0|=d[v]
    if rk(D,ALL)==rk(D,F0):
     T[w,'same residual source sharing exact positives deficient']+=1;break
   else:
    T[w,'stay']+=1
    out.append((w,E,X,Y,b,J,z,Z))
 print('required actual kernel dimensions on previous geometry+flow survivors',dict(T),flush=True)
 (P/'t10_rank3_m7_raw_survivors.json').write_text(json.dumps(out,separators=(',',':'))+'\n')

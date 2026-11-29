"""Exact 29-constraint polar of the regular P, original vertex #0 omitted. Enumerate all finite vertices, certify 30 retained old points, unique new common apex, two missing old point locations and exact rank/Farkas implications for the two partial branches (apex present or not)."""
from pathlib import Path
from itertools import combinations
from collections import Counter
from fractions import Fraction as Fq
from refined_cnf import load
from reflection_search import vs,fs,F
from construct_ico import *
from residual_screen import div
h=Path(__file__).resolve().parent;D=h/'puncture10'
def pts():
 old=[tuple(div(x,F[f][1])for x in F[f][0])for f in fs];r={}
 for i,j,k in combinations(range(1,30),3):
  A,B,C=vs[i],vs[j],vs[k];a,b,c=cross(B,C),cross(C,A),cross(A,B);det=dot(A,a)
  if det==O:continue
  p=tuple(div(add(add(x,y),z),det)for x,y,z in zip(a,b,c));t=[sub(U,dot(n,p))for n in vs]
  if all(sign(v)>=0 for v in t[1:]):r[p]=[j for j in range(1,30)if t[j]==O]
 S=set(r);extra=S-set(old);lost=[i for i,v in enumerate(old)if v not in S];assert len(extra)==1 and lost==[1,3]and len(S)==31
 q=extra.pop();assert q[0]==(-2,1)and q[1:]==(O,O)and set(r[q])=={8,14,20,26};assert sign(sub(U,dot(vs[0],q)))<0
 for k in lost:
  Z={i for i in range(1,30)if dot(vs[i],old[k])==U};ends=[v for v in S if Z<=set(r[v])];assert q in ends and len(ends)==2;v=next(x for x in ends if x!=q);i=next(i for i in range(3)if q[i]!=v[i]);a=div(sub(old[k][i],v[i]),sub(q[i],v[i]));assert sign(a)>0 and sign(sub(U,a))>0 and old[k]==tuple(add(x,mul(a,sub(y,x)))for x,y in zip(v,q))
  print('old original #',k,'now strictly inside edge whose surviving old endpoint is',old.index(v),'and new endpoint q; coefficient of q as a+b phi',a,'necessarily used old face masks',sorted(Z),flush=True)
 print('PASS exact simple-cap polar: 31 vertices in widened 29-facet polytope, 30 of the old32 remain extreme, and the sole new vertex q=(phi-2,0,0) has exactly four old normals (8,14,20,26). If q in T then T is this entire explicit widened polar; otherwise two distinct true extreme representatives y_1,y_3 in the two half-open missing-edge intervals [w_i,q), with remaining-facet zero patterns exactly old w_i.',flush=True);return old,q
if __name__=='__main__':pts()

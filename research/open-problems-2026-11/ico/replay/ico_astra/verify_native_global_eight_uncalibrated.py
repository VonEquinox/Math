"""Exclude t=7 by the failure-column / positive-short-circuit decomposition.
Two independent encodings of the signed plane multiset census are included:
one uses alternating triples in a projective semicircle; the other constructs
distinct rational plane axes and tests literal oriented 2x2 minors. All labels
may coincide, and cannot be assumed to have distinct projective directions."""
from native_global_balance_capacity import *
from native_graph_k5_planar_truecircuits import cir,rec
from itertools import combinations
from collections import Counter
import os
def audited(k):
 out=Counter();out2=Counter()
 for m in range(2,k+1):
  for C in rec(m,k):
   rt=[(s,s*i)for i,(p,q)in enumerate(C)for s,n in [(1,p),(-1,q)]for _ in range(n)]
   det=lambda a,b:a[0]*b[1]-a[1]*b[0]
   pair=[(a,b)for a,b in combinations(range(k),2)if rt[a]==(-rt[b][0],-rt[b][1])]
   pos=[(a,b,c)for a,b,c in combinations(range(k),3)if (vv:=[det(rt[a],rt[b]),det(rt[b],rt[c]),det(rt[c],rt[a])])and(min(vv)>0 or max(vv)<0)]
   nb=len(pair)+len(pos);fr=tuple(sorted((a*b for a,b in C if a*b),reverse=True));assert sum(fr)==len(pair)and cir(C)==nb;axis={abs(rt[a][1])for a,b in pair}
   if len(axis)>=2 and len(pair)>=4 and nb>=8:out[fr,nb]+=1
   if len(fr)>=2 and sum(fr)>=4 and cir(C)>=8:out2[fr,cir(C)]+=1
 assert out==out2=={((2,2),8):6};return dict(out)
S,X,ts=ge();f=T/'globalBalancedCap.dat';out='/tmp/ico9sixpure/globalBalanceCap';src=h/'native_global_balance_capacity.cpp';subprocess.run(['g++','-O3','-march=native',src,'-o',out],check=True);raw=subprocess.run([out,str(f),'7'],capture_output=True,text=True,check=True).stdout;print(raw.strip(),flush=True);assert 'K 7 complete 9 exact type subsets 491796152' in raw
D=Counter(sum(s&m==s for s in S)for I in combinations(range(12),8)for m in [sum(1<<i for i in I)]);assert max(D)==9 and D[9]==30 and sum(D.values())==495;print('eight singleton canonical rays native complete',D,flush=True)
print('first complete projective signed-direction order and exact determinant census',audited(7),flush=True)
# The 3D rank exclusion used in the proof when t=7. Every eight distinct
# original rays span at least five; a seven-set certificate suffices.
print('PASS t=7 excluded after all s=t-4 saturated pairs are excluded. Therefore t>=8; >=28 true physical columns use >=2 uncalibrated labels. No solution of unrestricted xc claimed.',flush=True)

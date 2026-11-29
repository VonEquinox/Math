from real_rays import *
from original_eleven_cone_game import A
from fractions import Fraction as F
from collections import Counter
import json
S,_=data0();V=list(zip(*S));R=[sum(1<<i for i,v in enumerate(z)if v!=O)for z in V]
def lin(T):
 L=[];I=[]
 for r in T:
  a=list(map(F,r))
  for b,i in zip(L,I):
   z=a[i]
   if z:a=[x-z*y for x,y in zip(a,b)]
  p=next((i for i,c in enumerate(a)if c),None)
  if p is not None:
   z=a[p];a=[x/z for x in a];L.append(a);I.append(p)
 return tuple(zip(L,I))
def aff(cols,ch,F):
 L=[i for i in range(32)if cols>>i&1]; C=[sumq(mul((a,0),v)for a,v in zip(r,ch)if a and v!=O)for r in A]
 T=[[*(r[i]for i in L),*c]for r,c in zip(A,C)];Z=[t for j,t in enumerate(T)if not(F>>j&1)];rr=len(lin(Z));r0=len(lin([t[:-2]for t in Z]));
 return rr==r0 and all(len(lin(Z+[t]))>rr for j,t in enumerate(T)if F>>j&1)
I=[];C=Counter()
for v in (P/'t11_rank2_rank7_n21_921_1_candidates.dat').open():
 q=list(map(int,v.split()));s,fb,fa,x,y,L,U,v,w,d=q;assert d==-1 and (v|w)==R[s]
 ch=tuple(v0 if v>>i&1 and not w>>i&1 else O for i,v0 in enumerate(V[s]))
 ok=aff(v&w,ch,fa|fb);C[ok]+=1
 if ok:I.append(q)
print('actual original singleton 32 values affine calibration',dict(C),flush=True)
(P/'t11_rank2_rank7_n21_921_1_affine_survivors.dat').write_text(''.join(' '.join(map(str,q))+'\n'for q in I))

"""Positive constructions on the whole exact raw nonunit/size frontier at k=7.
All constructions replayed in the original 15 membership bits. The upper bound
B<=floor((5m-70)/2) uses the actual point table: 2s+p<=6 for any nonunit,
whereas for ANY plane 2s+p<=10. 15/16 have the separate sharper proofs.
"""
from itertools import combinations,combinations_with_replacement as cwr,product
from collections import Counter
from pathlib import Path
import json,numpy as np
R={int(x) for x in open('raw4-catalogue.txt')};E=list(combinations(range(5),2));ii,jj=np.array(E).T
s=lambda m:(m&31).bit_count();p=lambda m:(m>>5).bit_count();w=lambda m:3*s(m)+p(m);I=lambda m:np.array([m>>i&1 for i in range(15)],np.int16)
assert all(2*s(m)+p(m)<=6 for m in R if w(m)<12) and max(2*s(m)+p(m) for m in R)==10
cut={tuple(i for i in range(5) if m>>i&1):m for m in R if (s(m),p(m))==(2,6)};single={tuple(i for i in range(5) if m>>i&1):m for m in R if (s(m),p(m))==(3,0)}
K=[next(m for m in R if all(bool(m>>(5+j)&1)==(h not in e) for j,e in enumerate(E)) and s(m)==0) for h in range(5)];V=[m for m in R if (s(m),p(m))==(2,2)];B=np.array([[int(i in e) for e in E] for i in range(5)],np.int16)
def pieces(n,k):
 return [np.bincount(b,minlength=k).astype(np.int16) for b in cwr(range(k),n)]
def seek(m):
 r=max(0,m-(5*m-70)//2);T0=m-r
 for v in range(3):
  vv=list(cwr(V,v));Base=np.array([sum((I(i) for i in x),np.zeros(15,dtype=np.int16)) for x in vv]);
  for k in range(T0-v+1):
   t=T0-v-k;U=2*r+2*v+3*t-35;P=6*r+6*k+2*v-70
   if U<0 or P<0 or U+P>5:continue
   for mult in cwr(range(k+1),5):
    if sum(mult)!=k:continue
    hk=np.array(mult);pair=(k-hk[ii]-hk[jj]);
    for ep in pieces(P,10):
     hd=7+ep-Base[:,5:]-pair;dg=hd@B.T-2*r;z=dg[:,ii]+dg[:,jj]-hd
     ok=(z.min(1)>=0)&(z%2==0).all(1)&((z@B.T)==2*dg).all(1)&(z.sum(1)==2*r)
     if not ok.any():continue
     for eu in pieces(U,5):
      rem=7+eu-Base[:,:5]-dg;ids=np.flatnonzero(ok&(rem.min(1)>=0)&(rem.max(1)<=t)&(rem.sum(1)==3*t))
      if len(ids):
       u=int(ids[0]);ar=list(vv[u]);left=rem[u].copy();
       for i,ct in enumerate(mult):ar.extend([K[i]]*ct)
       for e,ct in zip(E,z[u]//2):ar.extend([cut[e]]*int(ct))
       for _ in range(t):
        abc=tuple(sorted(np.argsort(-left)[:3].tolist()));assert left[list(abc)].min()>=1;left[list(abc)]-=1;ar.append(single[abc]);
       if np.any(left):raise RuntimeError('invalid uniform reconstruction')
       return ar
 return None
out={}
for m in range(17,25):
 x=seek(m);print(m,('found' if x else 'open'),flush=True)
 if x:
  assert len(x)==m and all(h in R for h in x);tot=sum((I(i) for i in x));b=sum(w(h)<12 for h in x);assert tot.min()>=7 and b==min(m,(5*m-70)//2);out[m]=x;print('  nonunit',b,'point counts',dict(Counter(tot.tolist())),flush=True)
open('four-k7-whole-frontier-witnesses.json','w').write(json.dumps(out,indent=1)+'\n')

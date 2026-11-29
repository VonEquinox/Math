"""Independent dual verifier: enumerate every possible (upper) source-column
intersection, and score only the integer-positive obligations saved by witnesses.
No LP, no precomputed rectangle atlas, never assume a true allowed entry positive."""
from verify_native_k5_projected_left_coldclosure import *
import numpy as np
L=json.load((z/'leftAllSlotModels.json').open());br=json.load((z/'leftEmptyBridge.json').open());bd=json.load((z/'leftEmptyBridgeDerivation.json').open());sets=[('leftAllSlotModels',L,[1,3,4,6,7]),('leftEmptyBridge',br,[0,1])]
for n,m,M,W in L:assert solve(n,m,M)==W,'different cold endpoint masks'
for ix0,k in enumerate((2,5)):
 n,m,M,W=L[k];nn,mm,MM,B=br[ix0];bb=bd[ix0];j=bb['label'];assert M==MM and (n,m)==(nn,mm)
 f=bb['fixedrow_ids'];v=bb['native_cols'];a,b,r,s=W[j];aa=a&~sum(1<<i for i in f)
 for c in v:aa&=sv[c]
 b1=b
 for i in iterbits(r):b1&=su[i]
 assert [aa,b1,r,s|sum(1<<i for i in v)]==B[j] and all(B[u]==W[u] for u in range(9)if u!=j)
def maximal(n,m,srcid,up):
 r,c,ir,ic=up
 # dual bitset pseudoconcept construction: add row exclusions on allowed columns
 C={c}
 for i in reversed(list(iterbits(r))):C|={J&su[i]for J in C if J&ic==ic}
 R=set()
 for J in C:
  if not J or ic&~J:continue
  I=r
  for j in iterbits(J):I&=sv[j]
  if srcid>=n+m:I&=restrict(I)
  if ir&~I or not I:continue
  K=c
  for i in iterbits(I):K&=su[i]
  R.add((I,K))
 assert R
 return R
for nm,seq,inds in sets:
 for c in inds:
  n,m,M,L0=seq[c];wt=json.load((z/('separate'+nm)/f'{c}.json').open());assert (wt['n'],wt['m'],wt['graph'],wt['lim'])==(n,m,M,L0);demand=0
  for w,d,(i,j)in wt['w']:
   assert isinstance(w,int)and 0<w<10**8
   if i<0:assert d==2 and j in F and not any(R>>j&1 for R in hiH)
   else:assert d==1 and su[i]>>j&1 and not any(R>>i&V>>j&1 for R,V in zip(hiH,[su[h]for h in H]))
   demand+=w*d
  caps=[]
  for k,up in enumerate(L0):
   R=maximal(n,m,k,up);a,b=np.array(sorted(R),dtype=np.int64).T;y=np.zeros(len(a),dtype=np.int64)
   for w,d,(i,j)in wt['w']:y+=w*((a>>j&1)if i<0 else ((a>>i)&(b>>j)&1))
   caps.append(int(max(y)))
  assert 0<sum(caps)<demand==wt['target']<2**53 and caps==wt['caps'];print('PASS exact source upper/demand',nm,c,sum(caps),demand,flush=True)
print('PASS all 7 strict reference-free recomputations; cold endpoint masks agree for all eight native classes.',flush=True)

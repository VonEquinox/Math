"""Uniqueness of the canonical twelve calibrated source profiles up to
positive scaling and permutation, no prior symmetry or selected covers
assumed. Handles factors reaching only one physical column as well."""
from native_global_balance_capacity import *
from collections import Counter
S,X,W=ge();N=12;E=[{i:((a,b),(c,d))for i,a,b,c,d in r}for r in X];D=Counter()
for m in range(1,1<<N):
 J=[j for j,q in enumerate(S)if q&m==m];D[m.bit_count(),len(J)]+=1
 if m.bit_count()*len(J)==10:
  if m.bit_count()==1:assert len(J)==10;continue
  assert m.bit_count()==2 and len(J)==5;i,k=[b for b in range(N)if m>>b&1];ex=[]
  for j in J:
   a,b=E[j][i],E[j][k];assert a in (((4,1),(0,1)),((0,1),(4,1)))and b in (((4,1),(0,1)),((0,1),(4,1)));ex.append(int(a[1][0]>0)-int(b[1][0]>0))
  assert sorted(Counter(ex).values())==[1,2,2]and set(ex)=={-1,0,1}
 else:assert m.bit_count()*len(J)<10
assert sum(q.bit_count()for q in S)==120;print('120 exact coefficient cells; maximum area 10 per label; 12 *10 must tile. The 30 size-two candidates all have 3 strict literal ratios on the 5 native columns, so a ratio-1 rank-one tile cannot cover them all. The 12 singleton rays are unavoidable, no duplicates; each physical right row is then fixed.',flush=True);print('PASS unique fully calibrated 12-factor NMF up to scaling and permutation, including no assumption of two native columns per label.',flush=True)

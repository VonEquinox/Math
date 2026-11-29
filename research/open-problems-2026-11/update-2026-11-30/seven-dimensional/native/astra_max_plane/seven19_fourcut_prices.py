"""Necessary all-subset capacities on both 4D matching quotients, from labelled coverable cut graphs. Preserves the exact 7 incidences at unaffected singleton coordinates in a zero-excess native spectrum. This is not an assumption that the cover or its 4D projection is symmetric."""
from pathlib import Path
from itertools import combinations,permutations
import numpy as np
E=list(combinations(range(8),2));D=list(combinations(range(5),2));
def targets(J,profile,catalog):
 g=J['graph'];edges=[e for j,e in enumerate(E)if g>>j&1];assert len(edges)==5 and J['profiles'][profile][0][0]==0 and len(J['layers'])==127
 src=np.concatenate([J['options'][str(i)][:,:127]for i,n in J['profiles'][profile][1]]);N=len(src);V=[(i,)for i in range(5)]+D
 # The fixed catalogue marked precisely its first two labels.
 A=[]
 for p in permutations(range(5)):
  if set(p[:2])!={0,1}:continue
  A.append([D.index(tuple(sorted((p[i],p[j]))))for i,j in D]);
 L=set()
 for row in Path(catalog).read_text().splitlines():
  c,mask,orb,hit,*w=map(int,row.split());
  if not hit:continue
  for u in A:
   v=[0]*10
   for i,z in enumerate(u):v[z]=(mask>>(2*i))&3
   L.add(tuple(v))
 X=np.array(sorted(L),dtype=np.int16);assert len(X)==12142+7483+3846+783
 U=np.array([[(i>>k)&1 for k in range(10)]for i in range(1,1024)],dtype=np.int16);cuts=[sum(1<<j for j,I in enumerate(V)if len(set(I)&set(e))==1)for e in D];out=[];rhs=[]
 for match in combinations(edges,3):
  covered=set().union(*map(set,match));
  if len(covered)!=6:continue
  parts=[(i,)for i in range(8)if i not in covered]+list(match);assert len(parts)==5
  def point(I):
   x=sum(1<<j for i in I for j in parts[i]);x=min(x,255-x);assert 1<=x<=127;return x-1
  zidx=[point(I)for I in V];native=src[:,zidx]@(1<<np.arange(15,dtype=np.int64));W=np.stack([(native==v).astype(np.int64)for v in cuts]);fixed=np.zeros(10,dtype=np.int16)
  for e in edges:
   p,q=[next(i for i,s in enumerate(parts)if x in s)for x in e];
   if p!=q:fixed[D.index(tuple(sorted((p,q))))]+=1
  Y=X[(X>=fixed).all(axis=1)]-fixed;assert len(Y)>0
  for j in range(0,len(U),60):
   u=U[j:j+60];s=Y@u.T;weights=u@W;allv=np.r_[weights,-weights].astype(np.int16);r=np.r_[s.min(axis=0),-s.max(axis=0)];out.extend(allv);rhs.extend(r)
 print('four-cut quotients',len(out)//2046,'labelled graph costs',len(out),flush=True);return np.array(out,dtype=np.int16),np.array(rhs,dtype=np.int64)

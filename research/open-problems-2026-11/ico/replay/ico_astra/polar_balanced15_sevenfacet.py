"""Forced facets in a same-dimensional intermediary between one of 11 chosen extremal points and its containing optimal balanced 15-point model. Uses only original supporting hyperplanes; all other optional interior/face points allowed."""
from polar_balanced15_polytope import *
from collections import Counter
def main():
 P,S=target();f=[sum(1<<i for i,v in enumerate(row)if v==O)for row in S];assert len(f)==31 and len(set(f))==31;quads=[]
 for a in f:
  k=[]
  for v in combinations((i for i in range(15)if a>>i&1),4):
   if len(ref([P[i]for i in v])[0])==4:k.append(sum(1<<j for j in v))
  assert k;quads.append(k)
 H=Counter();examples={};hf=(1<<15)-1
 for v in combinations(range(15),4):
  rem=hf^sum(1<<i for i in v);assert len(ref([P[i]for i in range(15)if rem>>i&1])[0])==5;nf=sum(any(not(m&~rem)for m in Qs)for Qs in quads);H[nf]+=1;examples[nf]=v
 print('all',sum(H.values()),'physical 11-subsets retain full homogeneous rank five; mandatory facet counts for any contained four-dimensional polytope containing all 11',dict(sorted(H.items())),'min',min(H),'minimal deletion example',examples[min(H)],flush=True)
if __name__=='__main__':main()

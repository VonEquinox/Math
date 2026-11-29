"""Every ≥7 fitted native stars on a nonphysical balanced row closes to one of 27 true ten-star hyperplanes. Classify exact common beta among all such rows, then bound native contacts of three rows (even when only >=27 targets are considered but h balanced)."""
from original_balanced_one_shore import data,run,Counter,h
from original_balanced_real import ker,O,div,ref
from itertools import combinations
from collections import defaultdict
def main():
 L=run(251,118);M=[x for x in L if x.bit_count()==10];R,S=data();G=defaultdict(list)
 from three_source_nearbalanced import modmat,rref
 Q=modmat(R,251,118);tests=0
 for mask in M:
  a=[j for j in range(30)if mask>>j&1];f=sorted({k for j in a for k in S[j]});Z=ker([R[k]for k in f]);assert len(Z)==1;v=Z[0];b=v[4:];t=next(q for q in b if q!=O);G[tuple(div(q,t)for q in b)].append(mask)
  for sub0 in combinations(a,7):
   A0=sorted({k for j in sub0 for k in S[j]});V=rref([Q[k]for k in A0],251,7);assert V is not None and len(V)==6;tests+=1
 assert tests==3240
 print('PASS all 3240 seven-of-ten restrictions have rank six already modulo251; the full ten-star exact nullvector is therefore forced in characteristic zero.',flush=True)
 print('balanced rank-six ten-star row strata by common slope',sorted(Counter(map(len,G.values())).items()),flush=True)
 best=0
 for b,L in G.items():
  import itertools
  for l in itertools.product(L,repeat=3):
   c=(l[0]|l[1]|l[2]).bit_count();best=max(best,c)
 print('PASS largest union of any three simultaneously realizable nonzero-slope ten-star blocks',best,'including repetition. If a three-row nonaffine balanced configuration fits >=27 natives, each row fits >=7 and is one of these blocks.',flush=True)
 return G
if __name__=='__main__':main()

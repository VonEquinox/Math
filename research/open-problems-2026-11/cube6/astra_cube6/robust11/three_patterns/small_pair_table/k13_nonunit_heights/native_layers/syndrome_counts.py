"""Ternary syndrome on actual 35 triple rows, factoring out the triple signals of all cuts and all (2,1,1,1) unit rows; 5 and 41 vanish on triples already."""
from itertools import combinations,combinations_with_replacement as cw
from pathlib import Path
import numpy as np,json
p=Path(__file__).resolve().parent;C=sorted((tuple(1-u.count(i)for i in range(7))for u in cw(range(7),5)),reverse=True)
cs=[tuple(sorted((1-a for a in c if a!=1),reverse=True))for c in C];tr=list(combinations(range(7),3));A=np.array([[int(sum(c[i]for i in t)==1)for t in tr]for c in C],int)%3
# Find an explicit parity-check basis; use the actual low columns rather than assuming an inclusion matrix identity.
low=np.vstack([A[[i for i,t in enumerate(cs)if t==typ]] - A[cs.index(typ)] for typ in [(2,1,1,1),(1,1,1,1,1)]])%3;rank=0;pivs=[]
for j in range(35):
 ix=np.nonzero(low[rank:,j])[0]
 if not len(ix):continue
 i=rank+ix[0];low[[rank,i]]=low[[i,rank]];low[rank]=(low[rank]*low[rank,j])%3
 for i in range(len(low)):
  if i!=rank:low[i]=(low[i]-low[i,j]*low[rank])%3
 pivs.append(j);rank+=1
free=[i for i in range(35)if i not in pivs];Z=np.zeros((len(free),35),int)
for r,j in enumerate(free):
 Z[r,j]=1;Z[r,pivs]=-low[:rank,j]%3
assert not np.any((low@Z.T)%3)
print('rank',rank,'dimension',len(free));np.savetxt(p/'ternary_parity_counts.txt',Z,fmt='%d')

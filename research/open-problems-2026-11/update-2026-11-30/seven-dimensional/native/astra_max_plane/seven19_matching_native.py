"""Finite necessary nine-sheet backbones for the two 5-cut matched trees. For each matching fold designate three actual newly genuine rows. Distinct slots and within-fold cut simplicity mean one of the enumerated partial systems occurs in any genuine cover; a given actual system may have several descriptions."""
from pathlib import Path
import numpy as np,sys,itertools,collections
from seven19_survivor_conflicts import data
from itertools import combinations

def build(ty,r):
 A,I,E,cap,ds=data(ty,r);G=[(0,1),(2,3),(4,5),(0,2),(3 if ty=='P'else 2,4)];e7=list(combinations(range(7),2));S=np.arange(1,128,dtype=int);AA=A[I];raw=[int(a)+(int(b)<<64)for a,b in AA['mask']];F=AA['flag'];labs=[(u,v)for u,v in combinations(range(8),2)];cg=[];C=[];out=[]
 for k in range(3):
  aa,bb=G[k];dia=sum(1<<m for m in range(1,128)if ((m>>aa^m>>bb)&1)==0);blocks=[(j,)for j in range(8)if j not in(aa,bb)]+[(aa,bb)];loc={v:i for i,c in enumerate(blocks)for v in c};old={tuple(sorted((loc[a],loc[b])))for j,(a,b)in enumerate(G)if j!=k};hc=[dia&sum(1<<m for m in range(1,128)if (m>>blocks[a][0]^m>>blocks[b][0])&1)for a,b in e7];ids=[i for i,f in enumerate(F)if (int(f)>>k)&1];ec={i:e7[hc.index(raw[i]&dia)]for i in ids};valid=[]
  for j in combinations(ids,3):
   e=old|set(ec[i]for i in j)
   if len(e)!=7 or any(all(v in e for v in combinations(t,2))for t in combinations(range(7),3)):continue
   valid.append(j)
  out.append(valid);print(ty,k,'options',len(ids),'edges',len(set(ec.values())),'triangle-free suitable triples',len(valid),flush=True)
 print('total geometric triple triplets',np.prod([len(z)for z in out],dtype=np.int64),flush=True);return AA,raw,out
if __name__=='__main__':build(*sys.argv[1:])

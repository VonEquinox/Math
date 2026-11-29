from nine_four_split_stress import Krows,group,h
from itertools import combinations
from collections import Counter
from sympy import Matrix
def get():
 K=Krows();G=group();R=set();counts=Counter()
 for D in combinations(range(30),3):
  X=Matrix([K[j]for j in D]);ns=X.T.nullspace()
  if any(all(v!=0 for v in z)for z in ns):R.add(D)
  counts[len(ns)]+=1
 n=len(R);o=[]
 while R:
  d=min(R);r={tuple(sorted(g[j]for j in d))for g in G};assert r<=R;R-=r;o.append((d,len(r)))
 print('native exact genuinely three-point stress supports over all triples',n,'orbits',o,'sorted nullity bins',dict(counts),flush=True);return o
if __name__=='__main__':get()

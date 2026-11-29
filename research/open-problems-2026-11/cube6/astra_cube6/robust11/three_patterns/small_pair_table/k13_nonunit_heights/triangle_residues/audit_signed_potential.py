"""Independent seven-label inversion and exact orbit invariants of the computed signed-array catalogue."""
from pathlib import Path
from itertools import combinations,permutations,product
from collections import Counter
from math import factorial
import sys
p=Path(__file__).resolve().parent;T=list(combinations(range(7),3));E=list(combinations(range(7),2));Q=list(combinations(range(7),5));ti={t:i for i,t in enumerate(T)};ei={e:i for i,e in enumerate(E)}
def edgekey(X):
 sig=[tuple(sorted(X[j]for j,e in enumerate(E)if i in e))for i in range(7)];groups=[list(permutations(i for i,s in enumerate(sig)if s==v))for v in sorted(set(sig))];best=None;stab=0
 for I in product(*groups):
  a=sum(I,());key=tuple(X[ei[tuple(sorted((a[i],a[j])))]]for i,j in E)
  if best is None or key<best:best=key;stab=1
  elif key==best:stab+=1
 return best,5040//stab
argv=list(map(int,sys.argv[2:]));k,L,e=argv;found=set();labelled=0;f=Counter();g=Counter();ex=None;end=False
for line in open(sys.argv[1]):
 t=line.split()
 if t[0]=='SUMMARY':assert tuple(map(int,t[1:4]))==(k,L,e)and int(t[-1])==len(found);end=True;continue
 assert t[0]=='potential';B=list(map(int,t[1:]));assert len(B)==35 and sum(B)==L
 nv=sum((max(0,-a)+1)//2 for a in B);assert nv<=e
 d=[sum(v for q,v in zip(T,B)if i in q)for i in range(7)];c=[sum(B[ti[tuple(sorted((*u,i)))]]for i in range(7)if i not in u)for u in E];X=[20*x-5*(d[i]+d[j])+2*L for x,(i,j)in zip(c,E)]
 assert all(x%10==0 for x in X)and all(sum(X[ei[x]]for x in combinations(q,2))==60*v for q,v in zip(T,B));assert all((10*k+sum(B[ti[t]]for t in combinations(q,3)))%3==0 for q in Q)
 key,m=edgekey(X);assert key not in found;found.add(key);labelled+=m;f[nv]+=1;g[nv]+=m
 # All-even n, signed singleton examples and edge cancellations are included only implicitly; here validate real label group without relying on the production triple signatures.
assert end;print('PASS all signed potentials via independent 60x real-edge inverse and seven-label weighted-graph orbit canonicalization, all 21 five-slice congruences');print('parameters',k,L,e,'unlabelled',len(found),'labelled',labelled,'by mandatory E cost',sorted(f.items()),'labelled',sorted(g.items()))

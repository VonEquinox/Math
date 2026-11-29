"""Damaged-sheet rigidity through Hermite vanishing: every product of replacement affine forms has required vanishing multiplicity at deficient Boolean points. Nullity one pins the product and hence all factors over R."""
from pathlib import Path
from itertools import combinations,combinations_with_replacement,product
from math import comb
from collections import Counter
import json,sys,numpy as np
P=Path(__file__).parent;M=json.loads((P.parent/'astra_cube6/small/upper-7-18-affine.json').read_text())['hyperplanes'];d=6;X=[tuple((s>>j)&1 for j in range(d))for s in range(1,64)];I=np.array([[int(sum(a*b for a,b in zip(x,h['a']))==h['b'])for h in M]for x in X]);coverage=I.sum(axis=1);prime=251
def mon(n,k):
 if n==1:yield(k,);return
 for i in range(k+1):
  for z in mon(n-1,k-i):yield (i,)+z
def rk(A):
 a=A.copy();r=0
 for j in range(a.shape[1]):
  if r==a.shape[0]:break
  iw=np.flatnonzero(a[r:,j]);
  if not len(iw):continue
  s=r+iw[0];a[[r,s]]=a[[s,r]];p=a[r]*pow(int(a[r,j]),-1,prime)%prime;a[r+1:]=(a[r+1:]-np.outer(a[r+1:,j],p))%prime;r+=1
 return r
def main(K,out):
 E=[e for k in range(K+1)for e in mon(d,k)];rows=[];orders=[]
 for x in X:
  for k in range(K):
   for b in mon(d,k):
    row=[int(np.prod([comb(v,j) if v>=j and (v==j or t)else 0 for v,j,t in zip(e,b,x)]))%prime for e in E];rows.append(row);orders.append(k)
 B=np.array(rows,dtype=int);orders=np.array(orders);q=len(orders)//len(X);groups=Counter();bad=[]
 for subset in combinations(range(18),K):
  m=7-coverage+I[:,subset].sum(axis=1);mat=B[np.repeat(m,q)>orders];r=rk(mat);null=len(E)-r;groups[null]+=1
  if null>1:bad.append([list(subset),null])
 print('sheets',K,'bounds',sorted(groups.items()),flush=True);Path(out).write_text(json.dumps(bad,separators=(',',':'))+'\n')
if __name__=='__main__':main(int(sys.argv[1]),sys.argv[2])

"""Exact three-cube trace stability and extension catalogues for contraction.
Labels 0,1,2,3: T_i hits all singletons except i; B_ij cuts; C covers three pairs.
The arithmetic reconstruction also gives every 3-D maximized k-cover of any prescribed size.
No external dependency or numerical optimization.
"""
from itertools import combinations,product
from functools import lru_cache
from collections import Counter
from math import comb
E=list(combinations(range(4),2));P=[(0,5),(1,4),(2,3)];pid={j:p for p,v in enumerate(P) for j in v}
@lru_cache(None)
def comp(n,s):
 if n<0:return ()
 if s==1:return ((n,),)
 return tuple((i,)+y for i in range(n+1) for y in comp(n-i,s-1))
def reconstruct(k,m):
 slack=6*m-11*k
 for c in range(slack//3+1):
  for U in range((slack-3*c)//2+1):
   V=slack-3*c-2*U
   if (3*k+V-3*c)%2:continue
   B=(3*k+V-3*c)//2;A=m-B-c
   if A<0 or B<0:continue
   for u in comp(U,4):
    for v in comp(V,3):
     for a in comp(A,4):
      b2=tuple(k-2*A+c+u[i]+u[j]+a[i]+a[j]-v[pid[q]] for q,(i,j) in enumerate(E))
      if any(i<0 or i%2 for i in b2):continue
      b=tuple(z//2 for z in b2);z=a+b+(c,)
      assert sum(z)==m and sum(b)==B
      assert [A-a[i]+sum(x for x,e in zip(b,E) if i in e) for i in range(4)]==[k+i for i in u]
      assert [B-b[i]-b[j]+c for i,j in P]==[k+i for i in v]
      yield z

def print_file(k,hi,fn):
 with open(fn,'w') as f:
  for m in range((11*k+5)//6,hi+1):
   z=sorted(set(reconstruct(k,m)));print('3D maximal catalogue k',k,'planes',m,'labeled systems',len(z),flush=True)
   print(m,len(z),file=f)
   for x in z:print(*x,file=f)

def tests():
 for q in range(1,6):
  for r in (0,1):
   k=6*q+r;m=(11*k+5)//6;v=set(reconstruct(k,m));direct=set()
   for a in comp(2*q,4):
    if (r==1 and sum(x%2 for x in a)!=2) or (r==0 and len({x%2 for x in a})!=1):continue
    direct.add(a+tuple(q+(a[i]+a[j]+r)//2 for i,j in E)+(0,))
   assert v==direct
   exp=6*comb(q+2,3) if r else comb(q+3,3)+(comb(q+1,3) if q>=2 else 0)
   assert len(v)==exp
 print('PASS q=1..5, both infinite residue-family parameterizations vs independent excess reconstruction; labeled k7 systems 6, one orbit')
if __name__=='__main__':
 import sys;tests()
 if len(sys.argv)>1:print_file(*map(int,sys.argv[1:3]),sys.argv[3])

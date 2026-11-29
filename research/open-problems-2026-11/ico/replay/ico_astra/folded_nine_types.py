"""Complete (over)enumeration of covolume >=16 projective codimension <=2 types of nine labelled sources, modulo only signed ray order, true circular dihedral transformations and permutations within identical directions. No symmetry of the actual lift. A persistent overcount between different combinatorial circuit models is harmless."""
from itertools import combinations
from collections import Counter
from pathlib import Path
import sys
h=Path(__file__).resolve().parent
def ttypes(rem,m):
 if not m:
  if not rem:yield ()
  return
 for t in range(1,rem-m+2):
  for p in range(t+1):
   for rest in ttypes(rem-t,m-1):yield ((p,t-p),)+rest
def canonical(a):
 if len(a)<=1:return tuple(sorted(a[0]))==a[0]if a else True
 pos=tuple(i for i,j in a);neg=tuple(j for i,j in a);u=pos+neg;d=len(a);v=[]
 for w in(u,u[::-1]):
  for x in range(2*d):
   z=w[x:]+w[:x];v.append(tuple(zip(z[:d],z[d:])))
 return a==min(v)
def cn(z,a):
 A=[[[],[]]for x in a];k=z
 for i,p in enumerate(a):
  for s in range(2):A[i][s]=list(range(k,k+p[s]));k+=p[s]
 assert k==9;c=[1<<i for i in range(z)]
 for x,y in A:c.extend((1<<i)|(1<<j)for i in x for j in y)
 for i,j,k in combinations(range(len(a)),3):
  for s in (0,1):c.extend((1<<u)|(1<<v)|(1<<w)for u in A[i][s]for v in A[j][1-s]for w in A[k][s])
 return sorted(c)
def go():
 d=Counter();df=Counter();A=0;used=set();represent=[]
 for z in range(10):
  for m in range(1,10-z):
   for q in ttypes(9-z,m):
    d[z,m]+=1
    if not canonical(q):continue
    C=cn(z,q);n=len(C)
    if n<16 or len(set(k for c in C for k in range(9)if c>>k&1))<9:continue
    key=(1 if m==1 else 2,z,tuple(C))
    if key in used:continue
    used.add(key);df[m,n]+=1;represent.append((m,z,q,C))
 with(h/'folded_nine_signed_charts.dat').open('w')as f:
  for i,(m,z,q,C)in enumerate(represent):print(i,1 if m==1 else 2,m,z,''.join(chr(97+a)+chr(97+b)for a,b in q),len(C),*C,file=f)
 print('PASS rank1/2 nine-slot source signed charts: all raw cyclic orders with all multiplicities',sum(d.values()),'distinct necessary candidate dictionaries with >=16-and-every-slot active',len(represent),'by N',sorted(Counter({k:sum(n for (m,v),n in df.items()if v==k)for m,k in df}).items()),flush=True)
if __name__=='__main__':go()

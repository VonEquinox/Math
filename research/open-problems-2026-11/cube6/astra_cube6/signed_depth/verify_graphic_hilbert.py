"""Hand-independent N=7 check: all signed classes, support-minimal classes, and character sum polynomial."""
from itertools import combinations,permutations
from collections import Counter
from math import comb
def binom(n,k):return comb(n,k)if 0<=k<=n else 0
def audit(N):
 edges=list(combinations(range(N),2));edge={ij:1<<i for i,ij in enumerate(edges)}
 def weight(e):return edge[tuple(sorted(e))]
 basis=[weight((0,i))^weight((0,j))^weight((i,j)) for i,j in combinations(range(1,N),2)];allf=[0]
 for t in basis:allf+= [z^t for z in allf]
 ff=sorted((f for f in allf if f.bit_count()%2==0),key=int.bit_count);prim=[]
 for z in ff:
  if z and not any((t&z)==t for t in prim):prim.append(z)
 layers=Counter(x.bit_count()//2 for x in ff)
 assert len(ff)==1<<(len(edge)-N)
 circles={}
 for k in range(3,N+1):
  cc={}
  for s in combinations(range(N),k):
   for t in permutations(s[1:]):
    if t[0]>t[-1]:continue
    p=(s[0],)+t;z=sum(weight(e) for e in zip(p,p[1:]+p[:1]));assert z not in cc;cc[z]=set(s)
  circles[k]=cc
 direct={z for k,cs in circles.items()if k%2==0 for z in cs}
 odd=[(z,s) for k,cs in circles.items()if k%2 for z,s in cs.items()]
 for (a,s),(b,t) in combinations(odd,2):
  if len(s&t)<=1:assert not a&b;direct.add(a|b)
 assert set(prim)==direct
 E=len(edge);coefs=[]
 for h in range(0,E+1,2):
  c=0
  for m in range(N+1):
   j=m*(N-m);i=E-j
   c+=comb(N,m)*sum((-1)**u*binom(j,u)*binom(i,h-u) for u in range(h+1))
  assert c%(2**N)==0 and c//(2**N)==layers[h//2];coefs.append(c//2**N)
 print('N',N,'classes',len(ff),'primitive holes',dict(sorted(Counter(t.bit_count()//2 for t in prim).items())),'whole graded numerator',coefs)
 return layers,prim
if __name__=='__main__':
 for N in range(4,8):layers,prim=audit(N)
 assert len(prim)==2170 and [layers[i] for i in range(10)]==[1,0,105,805,3255,5481,4515,1935,252,35]
 print('PASS independent minimal-submask, geometric circuits, and exact character-sum counts')

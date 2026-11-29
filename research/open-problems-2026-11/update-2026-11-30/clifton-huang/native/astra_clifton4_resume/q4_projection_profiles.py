"""All lattice-real normalized 4D nine-row profiles, with P/Q high-pair equality and an outer low zero-pair."""
from functools import cache,reduce
from itertools import permutations,product,combinations
from operator import xor
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
import sys
I=Path(sys.argv[1]);O=Path(sys.argv[2]);O.mkdir(parents=True,exist_ok=True)
p4=[x for x in range(1,32)if x.bit_count()<=2]
perm=[tuple(p4.index(sum(1<<p[j]for j in range(5)if v>>j&1))for v in p4)for p in permutations(range(5))]
@cache
def move(m,b):return sum(1<<i for j,i in enumerate(b)if m>>j&1)
T=set()
for ln in I.read_text().splitlines():
 x,y,*S=map(int,ln.split());T|={tuple(sorted(move(m,b)for m in S))for b in perm}
assert len(T)==845
@cache
def normal(m):
 A=[[F(x>>j&1)for j in range(5)]+[F(2)]for i,x in enumerate(p4)if m>>i&1]+[[F(1)]*5+[F(4)]]
 pv=[];k=0
 for i in range(5):
  s=next((t for t in range(k,len(A))if A[t][i]),None)
  if s is None:continue
  A[k],A[s]=A[s],A[k];A[k]=[v/A[k][i]for v in A[k]]
  for j,r in enumerate(A):
   if j!=k and r[i]:A[j]=[v-r[i]*w for v,w in zip(r,A[k])]
  pv.append(i);k+=1
 assert all(not any(r)for r in A[k:])
 free=[i for i in range(5)if i not in pv];out=[]
 for u in product(range(-28,32),repeat=len(free)):
  b=[None]*5
  for j,x in zip(free,u):b[j]=x
  for i,v in zip(pv,A):
   u=v[-1]-sum(v[j]*b[j]for j in free)
   if u.denominator!=1 or not -28<=u<32:break
   b[i]=int(u)
  else:
   assert sum(b)==4
   if sum(((sum(b[j]for j in range(5)if x>>j&1)==2)<<i)for i,x in enumerate(p4))==m:out.append(tuple(b))
 return tuple(out)
def raw(b):return sum((x//2&1)<<i for i,x in enumerate(b))
def odd(b):return sum((x&1)<<i for i,x in enumerate(b))
def zero(b):return sum((x==0)<<i for i,x in enumerate(b))
def jobs(R):
 fr=[i for i,b in enumerate(R)if odd(b)]
 if len(fr)not in (0,2):return
 if fr:
  a,b=fr
  if not odd(R[a])==odd(R[b]) or odd(R[a]).bit_count()!=2:return
  f=raw(tuple(x+y for x,y in zip(R[a],R[b])))
  z=[i for i in range(9)if i not in fr]
  U=reduce(xor,[raw(R[i])for i in z],0)
  for i in z:
   if raw(R[i])!=f:continue
   for a,b in combinations((j for j in z if j!=i),2):
    if raw(R[a])^raw(R[b])!=f:continue
    L=[j for j in z if j not in (i,a,b)]
    if reduce(xor,(raw(R[j])for j in L),0)==0:yield i,tuple(fr),(a,b),tuple(L)
 else:
  h=[raw(b)for b in R];s=reduce(xor,h,0)
  for i in range(9):
   if h[i]!=s:continue
   pa=[(j,k)for j,k in combinations(range(9),2) if i not in (j,k)and h[j]^h[k]==s]
   for p,q in combinations(pa,2):
    M={i,*p,*q}
    if len(M)==5:yield i,p,q,tuple(j for j in range(9)if j not in M)
res=set();N=0
for M in T:
 for R in product(*(normal(m)for m in M)):
  N+=1
  for i,p,q,l in jobs(R):
   p,q=sorted([tuple(sorted(R[j]for j in p)),tuple(sorted(R[j]for j in q))])
   L=tuple(sorted(R[j]for j in l))
   res.add((R[i],*p,*q,*L))
V=sorted({v for r in res for v in r});idx={v:i for i,v in enumerate(V)}
(O/'vectors.txt').write_text(''.join(' '.join(map(str,x))+'\n'for x in V))
(O/'assign.tsv').write_text(''.join(' '.join(str(idx[v])for v in r)+'\n'for r in sorted(res)))
print('845 real traces, coefficient profiles',N,'compatible jobs',len(res),'normals',len(V),'half job count',sum(any(odd(v)for v in r)for r in res))
K=Counter()
for R in res:
 for t in range(3):
  T=(1<<t)-1
  if sum((zero(v)&T)==T for v in R[5:])>=2:K[t]+=1
print('compatible jobs fixed singleton zero pair',dict(K))

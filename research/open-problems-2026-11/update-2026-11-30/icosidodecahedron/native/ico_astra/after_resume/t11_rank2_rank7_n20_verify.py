"""Reverse inspect every geometrically eligible singleton, independently
use Fraction RREF with both coordinates of Q(phi)."""
from real_rays import *
from original_eleven_cone_game import A
from itertools import permutations
from collections import Counter
from fractions import Fraction as F
import json
D=json.loads((P/'t11_rank2_rank7_n20.json').read_text());
S,_=data0();V=list(zip(*S));ST=ref(V)[0];sr=[sum(1<<i for i,v in enumerate(x)if v!=O)for x in V];ALL=(1<<32)-1
CI=[ALL^D['Z'][i]for i in D['J']]+[sr[i]for i in D['D']]

def lin(T):
 L=[];I=[]
 for r in T:
  a=list(map(F,r))
  for b,i in zip(L,I):
   z=a[i]
   if z:a=[x-z*y for x,y in zip(a,b)]
  p=next((i for i,c in enumerate(a)if c),None)
  if p is not None:
   z=a[p];a=[x/z for x in a];L.append(a);I.append(p)
 return tuple(zip(L,I))

def active(L,q):
 return all(lin([[A[j][i]for i in L]for j in range(30)if not(q>>j&1)]+[[A[k][i]for i in L]])!=lin([[A[j][i]for i in L]for j in range(30)if not(q>>j&1)]) for k in range(30)if q>>k&1)
@lru_cache(None)
def detect(R,F0):
 c=[j for j in range(30)if not(F0>>j&1)];i0=[j for j in range(32)if R>>j&1]
 # Do not perform the primary nonnegative sign propagation; is raw rank enough after it?
 while True:
  I=set(i0)
  for j in c:
   plus={x for x in i0 if A[j][x]>0};minus={x for x in i0 if A[j][x]<0}
   if not plus:I-=minus
   if not minus:I-=plus
  if len(I)==len(i0):break
  i0=sorted(I)
 M=[[A[j][i]for i in i0]for j in c];k=len(lin(M))
 return all(len(lin(M+[[A[j][i]for i in i0]]))==k+1 for j in range(30)if F0>>j&1)
@lru_cache(None)
def solvable(J,F0):
 # use reversed column selection and independent Fraction kernel and ranks
 L=ker([[V[j][i]for j in J]for i in reversed(ST)]);assert len(L)==1;L=L[0]
 s=dict(zip(J,map(sign,L)));G={a:tuple(mul(x,h if sign(h)>0 else neg(h))for x in V[a])for a,h in zip(J,L)}
 for a,b,c,d in permutations(J):
  if s[a]==s[b] or s[a]!=s[d]or s[b]!=s[c]:continue
  diff=tuple(sub(x,y)for x,y in zip(G[c],G[a]))
  lo=[max((O,neg(x)),key=lambda z:sign(z))for x in diff]
  hi=[x if sign(sub(x,y))<=0 else y for x,y in zip(G[a],G[b])]
  free=[i for i,(l,h)in enumerate(zip(lo,hi))if l!=h]
  M=[[*(A[j][i]for i in free),*sumq(mul((A[j][i],0),v)for i,v in enumerate(lo))]for j in range(30)]
  X=[a for j,a in enumerate(M)if not(F0>>j&1)];rr=len(lin(X));r0=len(lin([x[:-2]for x in X]));
  if rr!=r0:continue
  if any(len(lin(X+[x]))==rr for j,x in enumerate(M)if F0>>j&1):continue
  return True
 return False
# Recompute the singleton raw interval for all geometry before small amplitudes.
# Re-read the 198 candidates and check their complete identity in an independent
# Fraction elimination; run all other geometric pairs through the separate C++
# signed propagation to keep this compact cold verifier under one minute.
B0=[]
for l in (P/'t11_rank2_rank7_n20_broad_candidates.dat').open():
 c,f,s,d,R,*J=map(int,l.split());b=ALL
 for j in range(20):
  if not((c|d)>>j&1):b&=CI[j]
 assert R&b==R and detect(b,f|s),l
 B0.append((tuple(sorted(J)),f))
C=Counter(B0);assert len(B0)==198
for (J,f),m in C.items():assert not solvable(J,f),(J,f)
print('PASS independent Fraction reverse order: broad singleton 198 states,',len(C),'different physical quartet/sign pairs, no true small-grid calibrated arm')

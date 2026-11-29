"""Refined cover of every genuine coplanar nine-column physical slice.
A selected 9-of-10 must be contained in one of six actual decagon planes.
Use only all original 32 rows (no imposed additional face from a column
convex hull). Width-six UNSAT is proved by a finite positive rectangle
enumeration if it occurs; report otherwise."""
from pathlib import Path
from collections import Counter
from functools import lru_cache
from itertools import combinations
import sys,os,json
from real_rays import *
from gale_full_vertex_space import U
from polar_threelevel_pencils import sign
from refined_cnf import load
S=load(False)
W=[list(r)for r in zip(*S)]
p=ref(W)[0];assert len(p)==4
W=[[r[i]for i in p]for r in W]
Q=[]
for I in combinations(range(30),3):
 m=sum(1<<j for j in I)
 if any(k&m==m for k in Q):continue
 Z=ker([W[j]for j in I]);assert len(Z)==1
 x=Z[0];b=sum(1<<j for j,y in enumerate(W)if sumq(mul(a,b)for a,b in zip(x,y))==O)
 Q.append(b)
assert sorted(len([m for m in Q if m.bit_count()==k])for k in (10,))==[6] and max(m.bit_count()for m in Q)==10
F={b^(1<<j)for b in Q if b.bit_count()==10 for j in range(30)if b>>j&1}
assert len(F)==60
G=[list(map(int,l.split()))for l in (H/'eleven_native/H3target.dat').read_text().splitlines()]
def pm(b,g):return sum(1<<g[j]for j in range(30)if b>>j&1)
def test(mask0):
 m=mask0
 J=[j for j in range(30)if m>>j&1]
 C=[[r[j]for j in J]for r in S]
 V=[(i,j)for i in range(32)for j in range(9)if C[i][j]!=O];rk=len(V)
 ca=[sum(1<<j for j in range(9)if C[i][j]!=O)for i in range(32)]
 M=set()
 for i in range(1,512):
  rr=[k for k in range(32)if ca[k]&i==i]
  if not rr:continue
  q=511
  for r in rr:q&=ca[r]
  m=sum(1<<k for k,(a,b)in enumerate(V)if a in rr and q>>b&1)
  M.add(m)
 M=sorted(M)
 # Static incompatible private pairs from exact opposite diagonal ratio.
 inv=[0]*rk
 for u,(i,j)in enumerate(V):
  for v,(a,b)in enumerate(V):
   if sign(sub(mul(C[i][j],C[a][b]),mul(C[i][b],C[a][j])))>0:inv[u]|=1<<v
 E=[sum(1<<j for j,r in enumerate(M)if r>>i&1)for i in range(rk)]
 F=(1<<rk)-1
 T=(1<<len(M))-1
 def it(m):
  while m:
   b=m&-m;m^=b;yield b.bit_length()-1
 def flaws(A):
  for a in A:
   b=M[a] & ~sum(0 for k in A)
   ext=0
   for k in A:
    if k!=a:ext|=M[k]
   b&=~ext
   if any(inv[x]&b for x in it(b)):return True
  return False
 H0=Counter()
 def run(n,refined):
  cnt=0;terminal=0;stats=[]
  def go(T,have,I):
   nonlocal cnt,terminal
   cnt+=1;p=F^have;remain=n-len(I)
   if not p:
    terminal+=1
    if not refined:return I
    if len(I)<n:
     # Only reached if there were a smaller raw binary cover; unsupported
     # duplicate maximal rectangles then must be covered by another audit.
     raise RuntimeError('binary minimum was smaller; refine duplicate labels')
    return None if flaws(I)else I
   if remain<=0:return None
   sizes=sorted(((M[a]&p).bit_count()for a in it(T)),reverse=True)
   if sum(sizes[:remain])<p.bit_count():return None
   h=min((E[k]&T for k in it(p)),key=int.bit_count)
   if not h:return None
   for k in it(h):
    T^=1<<k
    f=go(T,have|M[k],I+(k,))
    if f is not None:return f
   return None
  rest=go(T,0,())
  print('physical decagon-nine',m,'true rectangles',len(M),'n',n,'refined',refined,'visited',cnt,'complete',terminal,'status',rest,flush=True)
  return rest
 assert run(5,False) is None
 d=run(6,True)
 if d is None:return 1
 print('UNRESOLVED actual maxrect types (rows, cols)',[[sorted({V[x][k]for x in it(M[i])})for k in (0,1)]for i in d],flush=True)
 return 0
total=0
while F:
 m=min(F);o={pm(m,g)for g in G};assert o<=F;F-=o
 n=test(m);total+=n*len(o);print('physical orbit',len(o),'excluded',bool(n),flush=True)
print('certified coplanar 9-subsets excluded through six labels',total,flush=True)

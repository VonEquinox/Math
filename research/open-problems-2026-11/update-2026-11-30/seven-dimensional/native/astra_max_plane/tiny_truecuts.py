"""Minimum number of actual cut planes when covering a three-cube with sevenfold multiplicity; native unlabelled trace set exact via rational linear rows."""
from fractions import Fraction
from itertools import combinations,combinations_with_replacement
from collections import Counter
import sys
def rank(rows):
 if not rows:return 0
 R=[list(map(Fraction,s))for s in rows];a=0
 for j in range(len(R[0])):
  h=next((h for h in range(a,len(R))if R[h][j]),None)
  if h is None:continue
  R[a],R[h]=R[h],R[a];y=R[a][j];R[a]=[v/y for v in R[a]]
  for h in range(len(R)):
   if h!=a:
    z=R[h][j];R[h]=[x-z*v for x,v in zip(R[h],R[a])]
  a+=1
 return a
def allgeom(n):
 p=[tuple((s>>i)&1 for i in range(n))for s in range(1,1<<n)];M={0}
 for k in range(1,n+1):
  for B in combinations(range(len(p)),k):
   v=[p[i]for i in B]
   if rank(v)<k:continue
   L=[r+(1,)for r in v];H=sum(1<<(s+1)for s,x in enumerate(p)if rank(L+[x+(1,)])==k);M.add(H)
 return sorted(M)
def run(n,m,k):
 pts=list(range(1,1<<n));M=allgeom(n);full=(1<<n)//2;mx=max(h.bit_count()for h in M if h.bit_count()!=full);cc=[h for h in M if h.bit_count()==full];nn=[h for h in M if h.bit_count()!=full and h.bit_count()>0 and not any(h!=v and h&v==h for v in M if v.bit_count()<full)];print('d,m,k',n,m,k,'cut/non',len(cc),len(nn));assert len(cc)==n*(n+1)//2
 for c in range(m+1):
  if c*full+(m-c)*mx<len(pts)*k:continue
  rem=m-c
  if len(pts)==7:
   nci=[tuple(int(h>>s&1)for s in pts)for h in nn];cache={}
   def no(res,z,low):
    K=(res,z,low)
    if K in cache:return None
    if sum(res)>z*mx or max(res)>z:return None
    if not any(res):return [low]*z
    if low==len(nn):return None
    if sum(r for r,on in zip(res,nci[low])if not on)>(z-1)*mx:pass
    for j in range(low,len(nn)):
     c0=nci[j];rr=tuple(max(0,d-v)for d,v in zip(res,c0));z0=no(rr,z-1,j)
     if z0 is not None:return[j]+z0
    cache[K]=0;return None
   from itertools import combinations_with_replacement
   for ed in combinations_with_replacement(cc,c):
    d=tuple(max(0,k-sum((x>>s)&1 for x in ed))for s in pts);z=no(d,rem,0)
    if z is not None:
     a=list(ed)+[nn[i]for i in z];assert len(a)==m and len([h for h in a if h in cc])==c and all(sum(h>>s&1 for h in a)>=k for s in pts);print('YES minimum',c,'witness',a,flush=True);return c
   print('NO',c,flush=True)
if __name__=='__main__':
 for m in map(int,sys.argv[1:]):run(3,m,7)

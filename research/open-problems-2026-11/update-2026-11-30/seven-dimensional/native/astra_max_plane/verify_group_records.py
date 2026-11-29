"""Subset sums versus joint rank/coset identity; no symbolic ladder implementation."""
from itertools import permutations,combinations
from math import factorial
from fractions import Fraction as F
from random import Random
r=Random(14385);cnt=[0,0,0,0,0]
def cone(a,mod,deep):
 n=len(a);N=factorial(n);v=[0]
 for s in a:v+=[j+s for j in v]
 Fh=sorted(set(vv for vv in v if vv>0 and vv%mod==0));w={h:0 for h in Fh}
 for m,x in enumerate(v):
  if x in w:
   p=m.bit_count();w[x]+=factorial(p-1)*factorial(n-p)
 W={h:F(0) for h in Fh};cnt[0]+=1;cnt[1]+=N
 for p in permutations(range(n)):
  s=0;mx=0;k=0;D={0}
  for j in p:
   s+=a[j]
   if s%mod==0 and s>mx:
    k+=1;mx=s;W[s]+=F(1,k*len(D))
   D.add(s%mod)
 assert W==w,(a,mod,W,w)
 T=[i for i,z in enumerate(a) if z%mod]
 q=min((m.bit_count() for m in range(1,1<<len(T)) if sum(a[T[j]] for j in range(len(T)) if m>>j&1)%mod==0),default=n+1)
 
 rates=[1]*n
 for e in range(2,mod+1):
  if mod%e:continue
  ou=[i for i,z in enumerate(a) if z%e]
  if not ou:continue
  qe=min((m.bit_count() for m in range(1,1<<len(ou)) if sum(a[ou[j]] for j in range(len(ou)) if m>>j&1)%e==0),default=n+1)
  for i in ou:rates[i]=max(rates[i],qe)
 for hcut in ['all','odd']:
  hs=Fh if hcut=='all' else Fh[1::2]
  b={h:1+r.randrange(7) for h in hs};L=sum(F(x,k) for k,x in enumerate(sorted(b.values(),reverse=True)[:n],1))
  assert sum(b[h]*w[h] for h in hs)<=factorial(n-1)*L*(n-len(T)+F(len(T),q))
  bs=sorted(b.values(),reverse=True)
  from math import comb
  L2=F(0)
  for k,bh in enumerate(bs[:n],1):
   MI=sum(F(1,max(I)) for I in combinations(rates,k))/comb(n,k)
   L2+=F(bh,k)*MI
  assert sum(b[h]*w[h] for h in hs)<=N*L2
  cnt[2]+=1
 if not deep:return
 for m,h in enumerate(v):
  if h not in w:continue
  S=[i for i in range(n) if m>>i&1];s=len(S)
  for tail in permutations(S[1:]):
   circ=(S[0],)+tail;H=[0]
   for i in circ[:-1]:H.append(H[-1]+a[i])
   D={z%mod for z in H};scores={z:[] for z in D}
   for i in range(s):
    mx=0;k=0;last=False;x=0
    for j in range(s):
     x+=a[circ[(i+j)%s]];last=x%mod==0 and x>mx
     if last:k+=1;mx=x
    if last:scores[H[i]%mod].append(k)
   assert all(len(ls)>0 and all(k==len(ls) for k in ls) for ls in scores.values())
   cnt[3]+=1;cnt[4]+=len(D)
for n in range(1,8):
 for _ in range(24 if n<7 else 8):
  M=r.choice([1,2,3,4,5,6]);a=tuple(r.randrange(-2*M,3*M+1) for i in range(n));cone(a,M,n<=6)
for a,M in [((1,1,1,1,1,1),2),((1,2,3,3,-1,-2),3),((1,1,1,1,1,1),3),((3,-2,1,2,-1,4),1)]:cone(a,M,True)
print('PASS integer-scaled signed normals',cnt[0],'permutations',cnt[1],'weighted capacities',cnt[2],'individual cycles',cnt[3],'cycle class epochs',cnt[4])

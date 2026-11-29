from itertools import combinations_with_replacement as multi,permutations
from math import factorial,comb,lcm
from fractions import Fraction as F
from collections import Counter
from verify_half_equality import sums
from functools import lru_cache
@lru_cache(None)
def CH(n):return [None]+[F(1,k*comb(n,k))for k in range(1,n+1)]
def need(v,h):
 s=0
 for i,x in enumerate(sorted(v,reverse=True),1):
  s+=x
  if s>=h:return i
 return 0
def enum(v):
 neg=[-x for x in v if x<0];pos=[x for x in v if x>0]
 d=sums(v);n=len(v);W=CH(n)
 def w(h):return sum(W[k]*d.get((k,h),0)for k in range(1,n+1))
 for h in range(1,8):
  s=need(pos,h);x=w(h)
  if not s:assert x==0;continue
  eq=(len(pos)==s and sum(pos)==h and not neg) or (all(s*y==h for y in pos) and all(s*y%h==0 for y in neg)and sum(v)>=h)
  assert s*x<=1 and (s*x==1)==eq,(v,h,s,x,eq)
 if not pos or min(pos)<2:return 0,0
 l=need(neg,min(pos)-1)
 if not l:assert w(1)==0;return 0,0
 eq2=sum(v)==1 and (len(pos)==1 or set(neg)=={1} and set(pos)=={l+1})
 assert (l+1)*w(1)<=1 and ((l+1)*w(1)==1)==eq2,(v,l,w(1),eq2)
 if n>6:return 1,0
 count=Counter()
 for a in permutations(v):
  t=0
  for i,x in enumerate(a):
   t+=x
   if t>0:break
  else:continue
  s=0;r=0;lo=0
  if t==1:count[0]+=1
  for y in reversed(a[i+1:]):
   s+=y
   if s<lo:
    lo=s;r+=1
    if t+s==1:count[r]+=1
 for r in range(l+1):assert F(count[r],factorial(n))==w(1),(a,r,w(1),count)
 return 1,1
if __name__=='__main__':
 k=neg=ins=0
 for n in range(1,9):
  for v in multi(range(-3,6),n):
   a,b=enum(v);k+=7;neg+=a;ins+=b
  print('n=%d positive-target comparisons=%d negative-knapsack bounds=%d full-permutation tail tests=%d PASS'%(n,k,neg,ins),flush=True)

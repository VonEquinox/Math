"""Exact branch under certified RCB≥k. Every partial label must retain a private positive cell."""
from residual_rrcb import *
from functools import lru_cache
import argparse

def fast(one,two,k,t=10,pv_source=None):
 # Constraint ordering by least number of touching rectangles.
 con=sorted(set(one)|set(two),key=lambda x:(x.bit_count(),x))
 ix={x:i for i,x in enumerate(con)}
 tbit=sum(1<<ix[x] for x in two)
 obit=sum(1<<ix[x] for x in one)&~tbit
 nrect=max(con).bit_length()
 b=[0]*nrect
 for i,rect in enumerate(con):
  while rect:
   j=rect&-rect;rect-=j;b[j.bit_length()-1]|=1<<i
 pv=[0]*nrect
 for i,rect in enumerate(pv_source):
  while rect:
   j=rect&-rect;rect-=j;pv[j.bit_length()-1]|=1<<i
 n=0
 end=monotonic()+t
 @lru_cache(150_000)
 def f(one,two,k,previous,covered):
  nonlocal n
  n+=1
  if n%1024==0 and monotonic()>end:raise TimeoutError
  todo=one|two
  if not todo:return ()
  if k<(2 if two else 1):return None
  # Disjoint quotas are certified lower bound; stop as soon as > k.
  taken=0
  use=0
  tt=two
  while tt:
   q=tt&-tt;tt^=q
   s=con[q.bit_length()-1]
   if not s&taken:
    use+=2
    if use>k:return None
    taken|=s
  tt=one
  while tt:
   q=tt&-tt;tt^=q
   s=con[q.bit_length()-1]
   if not s&taken:
    use+=1
    if use>k:return None
    taken|=s
  choice=con[(todo&-todo).bit_length()-1]
  variants=[]
  while choice:
   q=choice&-choice;choice^=q
   j=q.bit_length()-1;h=b[j]&todo
   u = pv[j] & ~covered
   use=tuple(sorted((mask&~pv[j]) for mask in previous))
   if u and all(use): variants.append((h.bit_count(),h,j,u,use))
  for _s,h,j,u,use in sorted(variants,reverse=True):
   A=(one&~h)|(two&h)
   B=two&~h
   a=f(A,B,k-1,tuple(sorted((*use,u))),covered|pv[j])
   if a is not None:return (j,*a)
  return None
 try:
  r=f(obit,tbit,k,(),0)
  if r is not None:
   assert all(sum(bool(1<<i&x) for i in r)>=1 for x in one)
   assert all(sum(bool(1<<i&x) for i in r)>=2 for x in two)
  return ('SAT' if r is not None else 'UNSAT'),n,r
 except TimeoutError:
  return 'unknown',n,None

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--state',type=int,default=121308943);ap.add_argument('--time',type=float,default=20);ap.add_argument('--cost',nargs='*',type=int,default=[4,5]);args=ap.parse_args()
 W=smaller_screen()
 for d,B,C,S,r in W:
  if B!=args.state:continue
  rect=rects(S)
  one,two=constraints(S,rect)
  pv_source=[sum(((u>>i&v>>j)&1)<<p for p,(u,v) in enumerate(rect)) for i,row in enumerate(S) for j,q in enumerate(row) if q!=O]
  x=fast(one,two,11-d,args.time,pv_source)
  print({'d':d,'B':B,'C':C,'size':(len(S),len(S[0])),'rect_count':len(rect),'ans':x},flush=True)

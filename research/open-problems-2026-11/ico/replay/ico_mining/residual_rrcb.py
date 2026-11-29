"""Exact refined covering DFS for tiny residuals; MILP scouting separate."""
from residual_screen import *
from itertools import combinations
from functools import lru_cache
from time import monotonic

def rects(S):
 n,m=len(S),len(S[0]); b=[sum((v!=O)<<j for j,v in enumerate(row)) for row in S]
 r={(1<<m)-1}
 for u in b:r|={x&u for x in r}
 pairs=[(sum(((v&u)==v)<<i for i,u in enumerate(b)),v) for v in r if v]
 return [(u,v) for u,v in pairs if u]

def constraints(S,rect):
 masks={}
 for i,row in enumerate(S):
  for j,q in enumerate(row):
   if q!=O:masks[i,j]=sum(((u>>i&v>>j)&1)<<k for k,(u,v) in enumerate(rect))
 double=set()
 for (i,j),(k,l) in combinations(masks,2):
  if i!=k and j!=l and sign(sub(mul(S[i][j],S[k][l]),mul(S[i][l],S[k][j])))>0:
   double.add(masks[i,j]|masks[k,l])
 def minimal(C):
  keep=[]
  for x in sorted(set(C),key=int.bit_count):
   if not any((v&x)==v for v in keep):keep.append(x)
  return keep
 two=minimal(double)
 one=minimal(masks.values())
 return one,two

def exact_search(one,two,k,t=1.0):
 n=0
 end=monotonic()+t
 @lru_cache(None)
 def f(one,two,k):
  nonlocal n
  n+=1
  if n%2048==0 and monotonic()>end:raise TimeoutError()
  if not(one or two):return ()
  if k<=0:return None
  if two and k<2:return None
  # disjoint constraints bound total number, prioritize demand two.
  packing=0; seen=0
  for j,C in ((2,two),(1,one)):
   for x in sorted(C,key=int.bit_count):
    if not (seen&x):
     seen|=x;packing+=j
  if packing>k:return None
  pool=min(one+two,key=int.bit_count)
  S=[]
  a=pool
  while a:
   q=a&-a;a-=q
   score=sum(bool(q&x) for x in one+two)
   S.append((-score,q))
  for _,q in sorted(S):
   rem=tuple(sorted(set(x for x in one if not x&q) | set(x for x in two if x&q)))
   t2=tuple(x for x in two if not x&q)
   t=f(rem,t2,k-1)
   if t is not None:return (q.bit_length()-1,*t)
  return None
 try:
  r=f(tuple(sorted(one)),tuple(sorted(two)),k)
  return ('SAT' if r is not None else 'UNSAT'),n,r
 except TimeoutError:return 'unknown',n,None

if __name__=='__main__':
 W=smaller_screen()
 results=[]
 for d,B,C,S,r in W:
  if not (4<=d<=7):continue
  rect=rects(S)
  one,two=constraints(S,rect)
  ans=exact_search(one,two,11-d,1.0)
  results.append({'d':d,'B':B,'C':C,'rank':r,'size':(len(S),len(S[0])),'rect_count':len(rect),'constraints':[len(one),len(two)],'ans':ans})
  print(results[-1],flush=True)
 (here/'residual_rrcb.json').write_text(json.dumps(results)+'\n')

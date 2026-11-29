"""Independent physical subset-weight sums vs end leaves in all labelled plane trees; all values exact. d is the sole large augmented coefficient; p visible +1; e the positive magnitudes of negative visible steps."""
from functools import lru_cache
from fractions import Fraction as F
from collections import Counter
from math import comb,prod
def fall(x,k):return prod(range(x-k+1,x+1))
def part(n,low=1):
 if n==0:yield ()
 for v in range(low,n+1):
  for t in part(n-v,v):yield (v,)+t
def real_loss(p,d,e):
 t=p+len(e);S={(0,0):1}
 for a in e:
  X=S.copy()
  for (v,k),m in S.items():
   if v+a<p:X[v+a,k+1]=X.get((v+a,k+1),0)+m
  S=X
 return 1-sum((F(m*comb(p,v+1),(v+k+1)*comb(t,v+k+1))for (v,k),m in S.items()if v+1<=p),F(0))
@lru_cache(None)
def tree_tail(P,deg,D): # P leaf labels; deg sorted internal arities; D required last leaves
 n=P+len(deg);assert P==1+sum(x-1 for x in deg)
 if D<=1:return F(1)
 if D>P:return F(0)
 if not deg:return F(1)
 A=counter=Counter(deg);v=F(1)
 for a,num in A.items():
  if a>=D:continue
  y=list(deg);y.remove(a);P1=P-a+1
  c=F(num*fall(P,a),fall(n-1,a)*P1)
  v-=c*sum((tree_tail(P1,tuple(y),s)for s in range(1,D-a+1)),F(0))
 assert 0<=v<=1
 return v
def loss(p,d,e):
 D=d-1;L=p+len(e);P=p+D;return F(fall(L+D-1,D-1),fall(P,D))*tree_tail(P,tuple(a+1 for a in e),D)
def simple(p,d,e):
 m=len(e)
 if d==2:return F(1,p+1)
 if d==3:return F(p+m+1,(p+1)*(p+2))
 if d==4:return F((p+m+1)*(p+m+2)-(p+3)*e.count(1),(p+1)*(p+2)*(p+3))
def test(p,d,e):
 a=real_loss(p,d,e);b=loss(p,d,e);assert a==b,(p,d,e,a,b)
 if d in(2,3,4):assert a==simple(p,d,e),(p,d,e,a,simple(p,d,e))
 L=p+len(e);D=d-1;P=p+D;up=F(fall(L+D-1,D-1),fall(P,D))
 assert a<=up and (a==up)==(not e or 1+min(e)>=D)
 return a
if __name__=='__main__':
 same={};n=0
 for d in range(2,10):
  for p in range(13):
   for e in part(p+d-2):
    x=test(p,d,e);key=(d,p,len(e),tuple(e.count(j)for j in range(1,d-2)))
    assert x==same.setdefault(key,x);n+=1
 for d,p,e in [(3,3,(4,)),(3,3,(1,3)),(3,3,(2,2)),(3,3,(1,1,2)),(4,4,(1,5)),(4,4,(2,4)),(4,4,(3,3))]:
  print('physical c=',d,'p=',p,'negatives',e,'exact deficit',test(p,d,e))
 print('PASS',n,'true rational weights versus tree tail, and all within each of',len(same),'distinct small-negative profiles coincide; d=2,3,4 closed forms verified.')

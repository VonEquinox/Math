'''Finite optimization of the mixed-sign orbit requirement. All N=11 partitions and original cut hits are integral.'''
from math import factorial,comb,prod
from collections import Counter
from functools import cache
import itertools
N=11;K=2520;Y=tuple(K//(t*(N-t))for t in range(1,6))
def parts(n,m=99):
 if n==0:yield ();return
 for i in range(min(n,m),0,-1):
  for f in parts(n-i,i):yield(i,)+f
def profile(b):
 a=tuple(1-i for i in b)+(1,)*(N-len(b));num=factorial(N)//prod(factorial(n)for n in Counter(a).values())
 D=[0]*5
 for t in range(1,6):
  h=sum(sum(a[i]for i in s)==1 for s in itertools.combinations(range(N),t));den=t*(N-t)*comb(N,t)
  assert not (num*h)%den;D[t-1]=num*h//den
 return num,tuple(D)
def classify():
 A=[];J={}
 for b in parts(9):
  cost,p=profile(b);kind=sum(i>=2 for i in b)
  if kind<=1:
   j=0 if kind==0 else 10-len(b);J[j]=p
  else:A.append((cost,p,b))
 A.sort();print('mixed orbits upto 220',[(z,b)for z,v,b in A if z<=220])
 for s in range(2,10):assert J[s]==tuple((comb(t,s)if t>=s else 0)+(comb(9-t,s)if 9-t>=s else 0)for t in range(5))
 def decomps(y):
  P=[J[s] for s in range(2,10)];D=[tuple(p[i]-p[i+1]for i in range(4))for p in P];u=tuple(y[i]-y[i+1]for i in range(4))
  def f(j,remaining,rows,sol):
   if j==len(D):
    if remaining==(0,0,0,0) and rows>=0:yield (rows,)+tuple(sol)
    return
   lim=min(([rows//P[j][4]] if P[j][4]>0 else [])+[z//h for z,h in zip(remaining,D[j])if h])
   for x in range(lim+1):
    yield from f(j+1,tuple(v-x*h for v,h in zip(remaining,D[j])),rows-x*P[j][4],sol+[x])
  yield from f(0,u,y[4],[])
 for mult in [1,2,3]:
  sol=next(decomps(tuple(h*mult for h in Y)),None);print("only binary/one-negative multiple",mult,sol)
 for j in range(1,3):
  for H in itertools.combinations_with_replacement([(z,p,b)for z,p,b in A if z<=220],j):
   z=sum(s for s,p,b in H)
   if z>220:continue
   y=tuple(a-sum(h[i]for s,h,b in H)for i,a in enumerate(Y));sol=list(decomps(y)); print('consider',z,[b for s,p,b in H],len(sol),sol[:1])
if __name__=='__main__':classify()

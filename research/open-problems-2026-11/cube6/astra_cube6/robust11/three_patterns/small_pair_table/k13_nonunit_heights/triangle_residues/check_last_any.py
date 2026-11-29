from itertools import combinations
from fractions import Fraction as F
import math,random
rng=random.Random(818923);cases=0
for n in range(7,13):
 ss=range(n);E=list(combinations(ss,2));T=list(combinations(ss,3));α=(n-3)*(n-6)//2
 for it in range(12):
  k=rng.randrange(3,10);y=rng.randrange(2,22);z=rng.randrange(3,20);cut=[];late=[];hi=[];zero=[]
  for _ in range(z):
   a=rng.sample(list(ss),2);cut.append([int(i in a)for i in ss])
  for _ in range(y):
   a=set(rng.sample(list(ss),n-4));v=rng.choice([i for i in ss if i not in a]);late.append([0 if i in a else -1 if i==v else 1 for i in ss]);zero.append(a)
  for _ in range(11):
   # Arbitrary fixed true rows, not necessarily unit.
   hi.append([rng.randint(-3,3)for i in ss])
  deck=hi+late+cut;s=[sum(c[i]==1 for c in deck)-k for i in ss]
  th={q:sum(sum(c[i]for i in q)==1 for c in hi)for q in T};t={q:sum(sum(c[i]for i in q)==1 for c in deck)-k for q in T};l={q:k+t[q]-th[q]for q in T}
  m=[sum(i in u for u in zero)for i in ss];b={e:sum(set(e)<=u for u in zero)for e in E};Y={q:sum(set(q)<=u for u in zero)for q in T}
  for i in ss:assert 3*(n-6)*m[i]==sum(t[q]for q in T if i in q)+(math.comb(n-1,2)-α)*k-α*s[i]-2*(n-3)*z-3*y+α*sum(c[i]==1 for c in hi)-sum(th[q]for q in T if i in q)
  S=F(sum(l.values())+3*math.comb(n-4,3)*y,n-2);D=[(sum(l[q]for q in T if i in q)+3*math.comb(n-5,2)*m[i]-S)/(n-3)for i in ss];ce={e:sum(l[q]for q in T if set(e)<=set(q))for e in E}
  for q in T:
   B=(sum(ce[i,j]-D[i]-D[j]for i,j in combinations(q,2))-(n-4)*l[q])/3;assert B.denominator==1 and (n-4)*Y[q]==(n-6)*sum(b[e]for e in combinations(q,2))+B
  cases+=1
print('PASS',cases,'actual mixed decks on n=7..12 labels; all native singles, triples, integer B and recovered pair-shadow identities evaluated independently as rationals')

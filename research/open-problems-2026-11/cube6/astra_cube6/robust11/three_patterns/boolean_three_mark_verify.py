from itertools import combinations
from collections import Counter
from random import Random
r=Random(418)
def triples(n):return list(combinations(range(n),3))
def hit(U,S):return (-1)**len(U.intersection(S))
def check(n,P,T):
 E=list(combinations(range(n),2));R=triples(n);full=set(range(n));ps=Counter(i for x in P for i in x);ts=Counter(i for x in T for i in x);pi=Counter(P);ti=Counter(e for x in T for e in combinations(x,2));m=P+T;B,C=len(P),len(T);w=lambda S:sum(hit(full-set(S),x)for x in m);u={i:(w((i,))-B+C)//2 for i in full};assert all(ts[i]-ps[i]==u[i]for i in full)
 D0={};par={}
 for s in R:
  x=w(s)-B+C-2*sum(u[i]for i in s);assert x%4==0;par[s]=(x//4)%2
  assert w(s)==B-C+2*sum(u[i]for i in s)+4*sum(pi[e]-ti[e]for e in combinations(s,2))+8*T.count(s)
 for e in E:D0[e]=(par[(0,*e)]if 0 not in e else 0)
 assert all(sum(D0[e]for e in combinations(s,2))%2==par[s]for s in R)
 if n%2:
  odd={i for i in full if sum(D0[e]for e in E if i in e)%2};de={e:(v^(len(odd&set(e))%2))for e,v in D0.items()};v={i for i in full if ps[i]%2};assert all(ti[e]%2==(de[e]^(pi[e]%2)^(len(v&set(e))%2))for e in E)
 return tuple(w((i,))for i in range(n)),tuple(w(s)%8 for s in R),{e for e in E if ti[e]%2}
def trade(x):a,b,c,d=x;return [(0,1,a),(0,1,b),(b,c,d),(a,c,d)],[(0,1,c),(0,1,d),(a,b,d),(a,b,c)]
for n in (5,7,9,11):
 for j in range(20):check(n,r.choices(list(combinations(range(n),2)),k=j%6),r.choices(triples(n),k=4+j%8))
for n in (6,8,10,12):
 if n==6:xs=[(2,3,4,5)]
 else:
  xs=[]
  for a in range(2,n,2):
   z=[j for j in range(2,n)if j not in (a,a+1)][:3];xs.extend([tuple(sorted(z+[a])),tuple(sorted(z+[a+1]))])
 A=[];B=[]
 for x in xs:u,v=trade(x);A+=u;B+=v
 va,wa,ea=check(n,[],A);vb,wb,eb=check(n,[],B);assert va==vb and wa==wb and ea^eb=={(i,j)for i in (0,1)for j in range(2,n)}
print('PASS: 80 odd-label actual measures including overlaps and repeated marks; explicit nonnegative equal-data, different pair-parity trades in even 6,8,10,12 labels.')

"""Fully labelled n=5 independent comparison against all integer triangle arrays whose sum could meet/improve each proposed maximum. No edge cutoff, no integer solver, no expectation used as a rejection test except the objective threshold."""
from itertools import combinations,product
from collections import Counter
def F(r,s,t):
 s,t=sorted((s,t));return [-s*t+2*s,s*t if s else 2*(t//2),s*t+2*(s*s//4+t*t//4)][r]
def parts(z):
 if not z:yield ();return
 a,*tail=z
 for k in range(len(tail)+1):
  for ls in combinations(tail,k):
   rem=[i for i in tail if i not in ls]
   for pair in parts(rem):yield ((a,*ls),*pair)
def compositions(t,n):
 if n==1:yield (t,);return
 for i in range(t+1):
  for v in compositions(t-i,n-1):yield (i,*v)
def models(n,r,s): # all assignments, rather than graph isomorphism classes
 t=n-s;E=list(combinations(range(n),2));A=set(range(s));B=set(range(s,n));ans=set()
 if r==0:
  if not s:return {tuple([0]*len(E))}
  for blocks in parts(list(range(n))):
   if any(len(B.intersection(q))-len(A.intersection(q))not in(0,1)for q in blocks):continue
   ix={j:i for i,c in enumerate(blocks)for j in c};ans.add(tuple((1 if(i in A)!=(j in A)else -2)if ix[i]==ix[j]else(-1 if(i in A)!=(j in A)else 0)for i,j in E))
 elif r==1 and s>=2:ans.add(tuple(int((i in A)!=(j in A))for i,j in E))
 elif r==1:
  for blocks in parts(sorted(B)):
   ix={j:i for i,c in enumerate(blocks)for j in c}
   for ys in product(range(2),repeat=len(B)):
    y=lambda j:ys[j-s];dif=[sum(1-2*y(j)for j in q)for q in blocks]
    if (s==0 and sum(a*a for a in dif)!=n%2)or(s==1 and any(a not in (0,1)for a in dif)):continue
    ans.add(tuple(1-2*y(j)if i in A else 2*(1 if y(i)!=y(j)else -1)if ix[i]==ix[j]else 0 for i,j in E))
 else:
  for y in product(range(2),repeat=n):
   if any(abs(len(c)-2*sum(y[j]for j in c))>1 for c in (A,B)):continue
   ans.add(tuple(1 if(i in A)!=(j in A)else 2*(y[i]!=y[j])for i,j in E))
 return ans
def check5():
 n=5;E=list(combinations(range(n),2));T=list(combinations(range(n),3));it=[[q for q,t in enumerate(T)if set(e)<=set(t)]for e in E];iv=[[q for q,t in enumerate(T)if i in t]for i in range(n)]
 for r in range(3):
  for s in range(3):
   v=F(r,s,n-s);T0=10*r-(3*v)//2;assert (3*v)%2==0
   expect=models(n,r,s);found=set();seen=0
   for m in range(T0+1):
    for a in compositions(m,10):
     seen+=1;C=[sum(a[q]for q in z)for z in it];D=[sum(a[q]for q in z)for z in iv];X=[6*c-3*D[i]-3*D[j]+2*m for c,(i,j)in zip(C,E)];d3=[2*r-z for z in X]
     if any(w%3 for w in d3):continue
     Q=tuple(w//3 for w in d3)
     if any((w%2)!=((i<s)!=(j<s))for w,(i,j)in zip(Q,E)):continue
     assert sum(Q)==v and all(sum(Q[j]for j,e in enumerate(E)if set(e)<=set(t))==2*(r-y)for t,y in zip(T,a));found.add(Q)
   assert expect==found,(r,s,len(expect),len(found),next(iter(expect^found)))
   print('n=5',r,(s,n-s),'value',v,'all distinct labelled equalities',len(found),'nonnegative arrays reconstructed',seen)
def basic():
 for n in (3,4):
  for r in range(3):
   for s in range(n//2+1):
    t=n-s;d=F(r,s,t);ub=2*r if n==3 else 4*r-((4*r-s*t)%2);assert d==ub;print('base',n,r,s,'upper',ub,'attained',d)
 for n in range(5,401):
  for r in (0,1,2):
   for s in range(n//2+1):
    t=n-s;v=F(r,s,t)
    # The exact induction threshold on each type of distinguished edge.
    if r==0:
     if s:assert -n+3+F(r,s-1,t-1)==v
     for a,b in [(s,t),(t,s)]:
      if a>=2:assert -2*(n-3)+F(r,a-2,b)<v
    if r==1:
     if s:assert 2*(n-2)-3*(n-3)+F(r,s-1,t-1)<v
     for a,b in [(s,t),(t,s)]:
      if a>=2:
       up=2+F(r,a-2,b);assert up<=v and(up==v)==(b in(0,1))
    if r==2:
     if s:assert n+1+F(r,s-1,t-1)<v
     for a,b in [(s,t),(t,s)]:
      if a>=2:assert 4+F(r,a-2,b)<v
 print('PASS all deletion formula controls N=5..400 both part choices and all r')
if __name__=='__main__':basic();check5()

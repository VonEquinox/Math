from cover_residue_semigroup import *
from itertools import combinations
L1=1
exc,yes,no=finite_dims(598)
assert yes==[1,2,3,4,6,7,8] and no==[22];print('1..598, all possibly harmonic denominations becoming central-sized:',exc,flush=True)
for n in range(2,251):
 L1=lcm(L1,n);q=[n*comb(n-1,j-1)for j in range(1,n+1)]
 lo=(n+2)//3; hi=2*n//3;assert lcm(*q[lo-1:hi])==L1
for t in range(1,9):
 n=3*(1<<t)-1;L=lcm(*range(1,n+1));q=[n*comb(n-1,s-1)for s in range(1,n+1)]
 assert [s+1 for s,d in enumerate(q)if L//d%2]==[1<<t,2<<t]
print('250 middle-third LCM identities and 8 two-adic sharp sequences checked',flush=True)
for n in range(1,19):
 out,D,cs=classify(n);L,H,q=parameters(n);g=L//H.denominator
 if n<=14:
  # Independent forward coin table considers each integer up to L; compare every actual k period via permutation by numerator.
  ok=[1]+[0]*(L-1)
  for x in range(1,L):ok[x]=any(x>=c and ok[x-c]for c in cs)
  blocked=[]
  for j in range(H.denominator):
   if not ok[j*g]:blocked.append(j)
  assert len(blocked)==out['eventual_gap_classes'] and max(blocked,default=0)==out['largest_gap_slack_index']
 print(n,'d',H.denominator,'least',min(cs),'eventual excess classes',out['eventual_gap_classes'],'max j',out['largest_gap_slack_index'],flush=True)
from math import isqrt
for n in range(40,801):
 p=next(p for p in range(n//3+1,n+1) if p>=2 and all(p%u for u in range(2,isqrt(p)+1)))
 if not(2*p<=n<3*p and p*p>n and p>3):continue
 q=[n*comb(n-1,j-1)for j in range(1,n+1)];r=n-2*p
 assert [s for s,d in enumerate(q,1)if not d%p]==list(range(r+1,p+1))+list(range(p+r+1,2*p+1))
 assert max(d for d in q if not d%p)==q[p-1]
print('Every closest-prime predicate and all prime-exposed individual layers exact for all qualifying 40..800.',flush=True)

large=[]
for n in range(2,60):
 D=n;cost=F(-1,n)
 for s in range(2,(n+1)//2+1):
  q=n*comb(n-1,s-1);new=lcm(D,q);cost+=F(new//D-1,q);D=new
 if cost>=F(1,60):large.append((n,cost))
assert large==[(5,F(1,60)),(7,F(3,140))]
print('Worst raw LP error: only dimensions 5 and 7 can reach 1+1/60 by the finite exact mixed-radix bound; 7 always has zero ceiling-gap.')

from itertools import combinations
from random import Random
from math import gcd
import sys
def bits(n):return tuple(combinations(range(n),2))
for N in range(5,14):
 rng=Random(N*559);E=bits(N);mask=[sum(1<<j for j,e in enumerate(E)if i in e)for i in range(N)]
 for tr in range(750):
  z=rng.randrange(14);b=rng.randrange(12);cut=[rng.choice(E)for _ in range(z)];ori=[rng.sample(range(N),2)for _ in range(b)];R=[]
  for _ in range(rng.randrange(25)):
   c=[1]*N
   for t in range(N-2):c[rng.randrange(N)]-=1
   R.append(c)
  full=R+[[int(i in e)for i in range(N)]for e in cut]+[[0 if i==h else 4-N if i==t else 1 for i in range(N)]for h,t in ori]
  K=[sum(c[i]==1 for c in full)for i in range(N)];S=[sum(c[i]==1 for c in R)for i in range(N)];B=[sum(c[i]+c[j]==1 for c in R)for i,j in E]
  delta=1+2*rng.randrange(4);m=rng.randrange(len(E)+1);H=set(rng.sample(range(len(E)),m));k=0
  P=[sum(c[i]+c[j]==1 for c in full)-k+delta*(e in H)for e,(i,j)in enumerate(E)]
  for i in range(N):
   idx=[j for j,e in enumerate(E)if i in e];r=sum(i in e for e in ori);y=sum(e[0]==i for e in ori);dh=sum(e in H for e in idx)
   rhs=(N-1)*k-(N-4)*K[i]-sum(B[e]for e in idx)+(N-4)*S[i]+(N-5)*b-2*z-(N-5)*r+sum(P[e]for e in idx)
   assert (N-2)*y==rhs-delta*dh
   if dh<(N-2)//gcd(N-2,delta):assert [j for j in range((N-2)//gcd(N-2,delta))if (rhs-j*delta)%(N-2)==0]==[dh]
print('PASS 6750 independent physical table→multi-weighted-mark incidence identities random N=5..13',flush=True)
N=7;E=bits(N);S=[sum(1<<e for e,v in enumerate(E)if i in v)for i in range(N)]
# Linear inversion is linear over F2; all 2^21 sums can be tested through Gray-basis accumulation once each.
def dy(x):return sum(((m&x).bit_count()%2)<<i for i,m in enumerate(S))
def ct(a):
 z=0
 for i in range(N):
  if a>>i&1:z^=S[i]
 return z
# Use the triangle quotient representative obtained by clearing all six edges incident to 0.
def rep(x):return x^ct(sum((x>>e&1)<<i for e,(a,i)in enumerate(E)if a==0))
r=[rep(1<<e)for e in range(21)];dh=[dy(1<<e)for e in range(21)];de=[dy(a)for a in r];C=[ct(i)for i in range(128)]
y=qr=ph=px=0
for i in range(1<<21):
 if i:
  j=(i&-i).bit_length()-1;y^=1<<j;qr^=r[j];ph^=dh[j];px^=de[j]
 assert y==(qr^C[ph^px])
for N in (6,8,10,12):
 E=bits(N);S=range(2,N);H={(i%2,i)for i in S};J={(1-i%2,i)for i in S};assert len(H)==len(J)==N-2 and H^J=={e for e in E if e[0]<=1<e[1]};assert all(sum(i in v for v in H)==sum(i in v for v in J)for i in range(N))
print('PASS all 2097152 seven-label mark graphs and four even-dimensional sharp boundary interface examples')

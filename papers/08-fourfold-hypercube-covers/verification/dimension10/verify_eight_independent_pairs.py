"""Crosscheck algebra of EIGHT_INDEPENDENT_PAIRS_FINAL_ZH.md, not a cover search."""
from itertools import product,permutations,combinations
from random import Random
R=Random(718538)
def dot(x,y):return (x&y).bit_count()%2
def jj(i,x,s):return ((x>>i)^dot(x,s)^((s>>i&1)*(x.bit_count()%2)))&1
def tt(x,y,z,s):
 return sum((x>>i&y>>i&1)*jj(i,z,s)+(y>>i&z>>i&1)*jj(i,x,s)+(z>>i&x>>i&1)*jj(i,y,s)for i in range(4))%2
def M(x,s):return x^(15 if dot(x,s)else 0)^(s if x.bit_count()%2 else 0)
def e3coef(rows):
 return sum(r[a]*s[b]*t[c] for r,s,t in combinations(rows,3)for a,b,c in permutations(range(3)))
def tri(r,s,t):return sum(r[a]*s[b]*t[c]for a,b,c in permutations(range(3)))
for s in range(16):
 assert all(tt(x,x,y,s)==dot(M(x,s),y)for x,y in product(range(16),repeat=2))
 if s.bit_count()%2==0:assert all(M(M(x,s),s)==x for x in range(16))
for trial in range(1900):
 s=R.randrange(16);axes=[R.randrange(16)for j in range(3)];ps=[dot(x,s)for x in axes]
 good=[[R.randrange(-4,5)for _ in range(3)]for _ in range(R.randrange(1,8))]
 for j in range(3):good[0][j]+=(sum(r[j]for r in good)%2)^ps[j]
 U=[[2*R.randrange(-4,5)+(a>>i&1)for a in axes]for i in range(4)]
 J=[[2*R.randrange(-4,5)+jj(i,a,s)for a in axes]for i in range(4)]
 H1=[2-sum(r[j]for r in good)for j in range(3)]
 C=[3*(H1[j]-2*sum(r[j]for r in J))%8 for j in range(3)] # inverse of 3 mod8
 F=[[2*J[i][j]+C[j]for j in range(3)]for i in range(4)]
 assert all((H1[j]-sum(F[k][j]for k in range(4)if k!=i)-2*J[i][j])%8==0 for i in range(4)for j in range(3))
 assert all(f[j]%2==ps[j]for f in F for j in range(3))
 raw=4*e3coef(good+F)
 for f,u,j in zip(F,U,J):raw+=4*tri(f,u,j)-2*tri(u,u,j)
 assert raw%4==0
 cols=[sum((r[j]%2)<<i for i,r in enumerate(good))for j in range(3)]
 p,q,r=ps;a,b,c=cols
 rhs=p*q*r+p*dot(b,c)+q*dot(c,a)+r*dot(a,b)
 assert (raw//4-tt(*axes,s)-rhs)%2==0
# The only codim-one binary length-four code with minimum distance 2 is the even one.
for s in range(1,16):
 code=[x for x in range(16)if not dot(s,x)]
 if min(x.bit_count()for x in code if x)>=2:
  assert s==15 and sum(x.bit_count()==2 for x in code)==6
assert max(sum(dot(x,s)for x in range(8))for s in range(8))==4
for d in (3,4,5):
 # For any quadratic delta and linear L, (1+delta)*(1+delta+L) has degree <=3.
 for trial in range(30):
  basis=[i for i in range(1<<d)if 0<i.bit_count()<=2];delta=R.sample(basis,R.randrange(len(basis)+1));L=R.randrange(1<<d)
  V=[]
  for x in range(1<<d):
   v=sum((x&i)==i for i in delta)%2
   V.append((1^v)&(1^v^dot(x,L)))
  for j in range(d):
   for x in range(1<<d):
    if x>>j&1:V[x]^=V[x^(1<<j)]
  assert not any(a and j.bit_count()>3 for j,a in enumerate(V))
print('PASS all 4096 repeated tensors, all 8 nonsingular even masks, 1900 physical integer trilinear jets and Boolean endgame.')

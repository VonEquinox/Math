"""Direct k=60 positive control for all deficiency-three series constraints.
Use the actual 20-fold polynomial on all 16 local branches; cube it before testing."""
from itertools import combinations,permutations
from math import comb
from pathlib import Path
import json,random
def run(mod=127,samples=17):
 data=json.loads((Path(__file__).parent/'certificate_examples/catalan_four_k20_D39.json').read_text())
 R0=[(list(set(permutations(sh))),v%mod) for sh,v in data['catalan_R']]
 cat=[comb(2*j,j)//(j+1)%mod for j in range(61)]
 def mul(a,b,n):
  c=[0]*n
  for i,x in enumerate(a):
   if x:
    for j,y in enumerate(b[:n-i]):c[i+j]=(c[i+j]+x*y)%mod
   if i+1>=n:break
  return c
 def inv(a,n):
  assert a[0]%mod;x=[pow(a[0],-1,mod)]
  for i in range(1,n):x.append(-sum(x[i-j]*a[j] for j in range(1,min(len(a)-1,i)+1))*x[0]%mod)
  return x
 rng=random.Random(302994)
 for _ in range(samples):
  v=[rng.randrange(1,mod) for _ in range(4)]
  powers=[[pow(b,j,mod)for j in range(61)]for b in v]
  roots=[[1]+[(-2*cat[j-1]*pow(b,j,mod))%mod for j in range(1,60)] for b in v]
  r=[0]*20
  for ps,c in R0:
   d=sum(ps[0]);r[d]=(r[d]+c*sum(__import__('math').prod(powers[i][j]for i,j in enumerate(a)) for a in ps))%mod
  q=r
  for b in v:q=mul(q,[1,-b],20)
  assert not any(q[18:])
  p=[q[j]*pow(cat[18-j],-1,mod)%mod if j<=17 else 0 for j in range(20)]
  assert p[0]
  layers={0:[1]+[0]*59}
  for mask in range(1,16):
   bit=(mask&-mask);i=bit.bit_length()-1;layers[mask]=mul(layers[mask^bit],roots[i],60)
  # Construct actual degree-39 symbol: four-variable coefficient blocks have only <20 jets.
  trueblocks={m:mul(p,layers[15^m],20) for m in range(16)}
  lifts={m:mul(trueblocks[m],layers[m],60) for m in range(16)}
  corner=[]
  for ep in range(16):
   a=[sum((-1)**((ep&m).bit_count())*lifts[m][i] for m in lifts)%mod for i in range(60)]
   if ep:assert not any(a[:20])
   cube=mul(mul(a,a,60),a,60)
   if ep:assert not any(cube)
   corner.append(cube)
  # Top Walsh coefficient of actual product, now modulo the full order-60 jet.
  p3=mul(corner[0],inv(layers[15],60),60);p3=[x*pow(16,-1,mod)%mod for x in p3]
  assert p3[0] and not any(p3[57:]) # L=59, degree P cap 56
  q3=[(x*cat[58-i]*pow(2*(59-i)-3,-1,mod))%mod if i<=56 else 0 for i,x in enumerate(p3)]
  e=[1]
  for b in v:e=mul(e,[1,-2*b,b*b],60)
  r3=mul(q3,inv(e,60),60)
  assert not any(r3[49:]) # cap L-11=48
  for h in (2,3,4):
   for T in combinations(range(4),h):
    z=[1]
    for i in T:z=mul(z,[0]+roots[i][1:],60)
    for l in range(2 if h==2 else 1):
     # Direct shell, using actual P.
     assert sum(p3[j]*z[59-l-j] for j in range(60-l))%mod==0
     # Same sample row as the compressed R matrix, independently reconstructed.
     mom=[(z[m-l]*(2*m-3)*pow(cat[m-1],-1,mod))%mod if m>=max(2,l) else 0 for m in range(60)]
     w=mul(e,mom,60); assert sum(r3[j]*w[59-j] for j in range(49))%mod==0
 print('PASS: true 39-degree witness cubed and checked at all 16 sign branches,',samples,'independent label samples, all',17*samples,'third-gap rows; prime',mod)
if __name__=='__main__':run()

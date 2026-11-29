"""Native integer pointwise test, not an LP or an SDP, for the Walsh/Catalan cone examples."""
from math import comb,gcd,lcm
from fractions import Fraction as F
def sign(a,m):return (-1)**((a&m).bit_count())
def neg(r):
 q=2*r;return [e for e in range(1<<(q-1)) if (e.bit_count()+r)%2]
def verify(r,chars):
 q=2*r;B=1<<(q-1);eta=neg(r);M=len(eta)
 assert M==2**(q-2);cat=comb(2*r-2,r-1)//r;assert cat*r==comb(2*r-2,r-1)
 ds={t:d for t,d in chars};D=lcm(*ds.values());numer=[D+sum((D//d)*sign(e,t)for t,d in chars)for e in eta]
 assert min(numer)>0 and sum(numer)==M*D and lcm(*(D//gcd(D,y)for y in numer))==D
 ev={}
 for t,d in chars:
  j=t.bit_count();s=(-1)**(j//2)*F(comb(q,r)*comb(r,j//2),2*comb(q,j))
  assert s.denominator==1 and int(s)%d==0 and j%2==0;ev[t]=int(s)
 assert ev[min(ds,key=int.bit_count)]==-cat
 for z in range(B):
  tot=sum(y for e,y in zip(eta,numer) if (e^z).bit_count()==r)
  want=0 if z.bit_count()%2==0 else comb(q,r)//2+sum(sign(t,z)*(ev[t]//d)for t,d in chars)
  assert tot==D*want,(r,z,tot,D,want)
 p=' + '.join(f'chi_{t:b}/{d}'for t,d in chars)
 print('n',q-1,'M',M,'uniform +',p,'native rows',B,'LAMBDA DENOMINATOR',D)
def four():
 q=6;m=3;weights=[(1<<i,1)for i in range(q)];tri=[(0,1),(0,2),(1,2)]
 for z in range(1<<5):
  h=sum((e^z).bit_count()==3 for e,_ in weights);c=sum(((z>>i)^(z>>j))&1 for i,j in tri)
  want=int(z.bit_count()in(2,4))+c//2;assert c in (0,2)and h+2*c==4*want
 assert len(weights)+2*len(tri)==4*m
 print('n 5 positive face origin-safe 4-fold minimal homogeneous target, 12 actual planes all 32 rows PASS')
def ortho(r):
 q=2*r;h=neg(r);allm=(1<<q)-1
 tt=[k for k in range(1<<q) if not k.bit_count()%2 and k<(k^allm)]
 assert len(tt)==len(h) and all(max(t.bit_count(),(t^allm).bit_count())>=4 for t in tt)
 # Orthogonality exact by checking all products against the constant function once (characters form group).
 for k in range(1<<q):
  if k.bit_count()%2:continue
  s=sum(sign(k,e) for e in h)
  assert s== (len(h) if k==0 else (-1)**(r+1)*len(h)if k==allm else 0)
 print('orthogonal marked weights, not merely assumed symmetric, q=',q)
def vp(n,p):
 a=0
 while n:n//=p;a+=n
 return a
def radfac(d):
 m=d;p=2;f={}
 while p*p<=m:
  while m%p==0:f[p]=f.get(p,0)+1;m//=p
  p+=1
 if m>1:f[m]=1
 return f
for r in range(3,7):ortho(r)
four()
for r,d in [(3,2),(4,5),(5,14),(6,3),(6,7)]:verify(r,[(3,d)])
verify(4,[(3,5),(15,3)])
for d in range(2,4001):
 f=radfac(d);rad=1
 for p in f:rad*=p
 u=d*rad-2
 for p,a in f.items():
  assert (u+2)%p**(a+1)==0 and (u+1)%p and vp(2*u,p)-2*vp(u,p)>=a
print('PASS D=2..4000 Catalan divisibility, direct all-row witnesses above; general proof is symbolic')

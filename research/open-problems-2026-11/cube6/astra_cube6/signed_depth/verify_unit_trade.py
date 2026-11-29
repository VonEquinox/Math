"""Check raw real hyperplane incidences for the paired cube trade. Unit weights and row integrality checked independently."""
from math import comb,gcd,lcm
from fractions import Fraction as F
def sign(z):return (-1)**z.bit_count()
def check(b,d):
 assert comb(b,b//2)%d==0
 q=2*b+2;n=q-1;D=1<<n;m=1<<b
 a=[]
 for e in range(m):
  s=0
  for i in range(b):s|=1<<(2*i+((e>>i)&1))
  # one negative per pair; both leftovers are positive; current binary chart takes z_(q-1)=+1
  w=d+sign(e);a.append((s,w))
 assert sum(w for s,w in a)==m*d and lcm(*(d//gcd(d,w)for s,w in a))==d
 if b<=6:
  for s,w in a:
   hits=[z for z in range(1,D)if (s^z).bit_count()==b+1]
   harm=sum(F(1,z.bit_count()*comb(n,z.bit_count()))for z in hits);assert harm==1
  touched=0;ways=set()
  for z in range(D):
   h=[(s,w)for s,w in a if (s^z).bit_count()==b+1];r=sum(w for s,w in h)
   alt=r-d*len(h);ways.add(alt);assert alt%d==0 and r%d==0 and r>=0
   allsplit=all((z>>(2*i)&3)in(1,2)for i in range(b));c=z>>(2*b)&1
   if not allsplit or bool(c)!=(b%2==0):assert alt==0
   else:assert abs(alt)==comb(b,b//2);touched+=1
  assert touched==1<<b and ways=={-comb(b,b//2),0,comb(b,b//2)}
  print('native n=',n,'m=',m,'positive unit weights exact to all',D,'rows, signed values',sorted(ways),'denominator',d,flush=True)
 else:
  print('symbolic (no row sweep) n=',n,'unit pair count',b,'central coefficient',comb(b,b//2),'denominator',d)
for b,d in [(2,2),(3,3),(4,3),(4,6),(5,5),(6,4),(6,20)]:check(b,d)
for d in range(2,101):assert comb(2*d-2,d-1)%d==0
print('PASS original ±1 unit hyperplanes, harmonic saturation, incidence integrality and smallest coordinate denominator.')

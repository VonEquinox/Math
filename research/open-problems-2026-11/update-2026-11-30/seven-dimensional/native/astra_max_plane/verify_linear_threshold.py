from linear_threshold_decider import decide
from fractions import Fraction as F
from itertools import product,combinations_with_replacement
from math import factorial
from random import Random

def raw(c):
 n=len(c);sn=[F(0)]*(1<<n);v=0
 for k in range(1,len(sn)):
  bit=k&-k;sn[k]=sn[k^bit]+c[bit.bit_length()-1]
  if sn[k]==1:a=k.bit_count();v+=factorial(a-1)*factorial(n-a)
 return F(v,factorial(n))
def check(c):
 w=raw(c);r=len(c)*(1-w)
 for h in [F(0),r,max(0,r-F(1,31)),r+F(1,31)]:
  z=decide(c,h);assert z['near']==(r<=h),(c,r,h,z)
  if 'exact_weight' in z:assert w==F(z['exact_weight'])
  if 'scaled_deficit_lower' in z:assert F(z['scaled_deficit_lower'])<=r
 return 4
ct=0
for n in range(1,8):
 for c in combinations_with_replacement([F(-4),F(-1),F(0),F(1),F(2),F(1,2),F(4,3)],n):
  ct+=check(c)
rs=Random(6447908)
for n in range(7,13):
 for k in range(8):
  ct+=check([rs.choice([F(1),F(-777),F(0),F(10**61+9,10**57+7),F(-10**55+17,10**54+3),F(5,7)]) for _ in range(n)])
print(ct,'standalone threshold decisions including exact boundary and high-bit rationals passed; no auxiliary deficit or height assumptions')

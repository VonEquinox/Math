from fractions import Fraction
from pathlib import Path
from sympy import Poly,cyclotomic_poly,symbols
z=symbols('z')
best=None; ws=[]; cnt=0
for line in Path(__file__).with_name('interior_arc_candidates.txt').read_text().splitlines():
 n,*v=map(int,line.split()); mod=Poly(cyclotomic_poly(n,z),z)
 v=[0,*v]
 pairs=list(zip(v[::2],v[1::2]))
 q=[z**((a+b)%n) for a,b in pairs]
 s=[z**a+z**b for a,b in pairs]
 if any(not Poly((s[j]-s[0])*(q[1]-q[0])-(s[1]-s[0])*(q[j]-q[0]),z).rem(mod).is_zero for j in (2,3)):continue
 cnt+=1
 arc=Fraction(max(v),n)
 if best is None or arc<best:
  best=arc;ws=[(n,pairs)]
 elif arc==best:ws.append((n,pairs))
print('Verified',cnt,'successes; minimum',best,'witnesses',ws)

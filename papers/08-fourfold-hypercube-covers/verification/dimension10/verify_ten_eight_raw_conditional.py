from verify_ten_common_singletons import halfcap
from fractions import Fraction as F
from itertools import product
out=[]
for n4 in (0,1):
 bag=[]
 for t in product(range(8),repeat=3):
  if sum(t)<32-24-n4:continue
  bag.append(sum(F(5,16)if v==2 else halfcap(v)for v in t)+(8-n4)*F(3,8)+n4*F(5,16))
 out.append(max(bag))
assert out==[F(255,64),F(251,64)];print('PASS: conditioned true incidences',out)

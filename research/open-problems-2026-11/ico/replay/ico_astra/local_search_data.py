from near_symmetric_support import *
from fractions import Fraction
def interp():
 a=json.loads((here/'full_minus_antipodes_11.json').read_text()); J=a['retained_original_columns'];seeds=[];db=[sum(1<<j for x,j in D if x==i) for i in range(32)]
 # extremal enlargement by row first or column first
 for first in range(2):
  rec=[]
  for aa,bb in a['components']:
   ra=sum(1<<i for i,v in enumerate(aa)if any(Fraction(h) for h in v));cb=sum(1<<J[j]for j,v in enumerate(bb)if any(Fraction(h)for h in v))
   if first:ra=sum(1<<i for i,v in enumerate(db)if not v&cb)
   cb=((1<<30)-1)
   for i in range(32):
    if ra>>i&1:cb&=~db[i]
   rec.append(cb)
  seeds.append(rec)
 for j in range(12):seeds.append([b for k,(a,b) in enumerate(cat) if k!=j])
 with open('/tmp/ico_search.dat','w')as f:
  print(*db,file=f);print(len(E),len(strict),len(seeds),file=f)
  for i,j in E:print(i,j,file=f)
  for x,y in strict:print(x,y,file=f)
  for h in seeds:print(*h,file=f)
if __name__=='__main__':interp()

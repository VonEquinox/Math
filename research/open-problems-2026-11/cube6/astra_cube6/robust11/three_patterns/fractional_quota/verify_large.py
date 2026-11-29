"""Independent elementary DP for the explicit b=100 mixture: multiply the signed Laurent factors (1+z X^c_i), then inspect coefficient X^1 in each size. No scipy, NumPy, integer-sorted geometry or grouped-negative counting."""
from fractions import Fraction as F
from math import comb
from collections import defaultdict
from pathlib import Path
import json,sys
p=Path(__file__).resolve().parent;fname=sys.argv[1] if len(sys.argv)>1 else'through-upper-100.json';q=json.loads((p/fname).read_text());b=q['b'];cover=[F(0)]*(b+1);total=F(0)
for part,ww in q['primal']:
 w=F(ww);total+=w;ones=1+sum(part);c=[1]*ones+[-j for j in part]+[0]*(b-ones-len(part));assert len(c)==b and sum(c)==1 and w>0
 # Keep exact cardinality; process zeros last to limit support during the first half.
 dp=[defaultdict(int) for _ in range(b+1)];dp[0][0]=1
 for i,t in enumerate(c):
  for j in range(i+1,0,-1):
   for k,z in dp[j-1].items():dp[j][k+t]+=z
 for j in range(1,b):cover[j]+=w*dp[j][1]/comb(b,j)
assert total==F(q['J_upper'])and min(cover[1:b])>=1;delta=total-sum(F(1,j)for j in range(1,b));assert delta==F(q['delta_upper'])
print('b',b,'valid',len(q['primal']),'true orbit rows, exact total',total,'minimum true normal class coverage',min(cover[1:b]),'delta',delta,'approximately',float(delta));print('C < 1/3:',delta<F(1,3));print('PASS')

"""All oriented 9-element rank-two real Gale types counted by ordering
distinct projective axes in [0,pi), recording multiplicities on each sign.
No H3, realizability, cyclic symmetry, or non-native circuit assumed."""
from collections import Counter,defaultdict
from itertools import combinations
from pathlib import Path
import json
def cir(q):return sum(a*b for a,b in q)+sum(a*v*c+b*u*d for i,(a,b)in enumerate(q)for j,(u,v)in enumerate(q)if i<j for k,(c,d)in enumerate(q)if j<k)
# For theta_1<theta_2<theta_3 in a semicircle the middle ray lies in cone
# of the extremes, so only alternating signs count.
def rec(k,tot=9,q=()):
 if not k:
  if tot==0:yield q
  return
 for t in range(1,tot-k+2):
  for a in range(t+1):yield from rec(k-1,tot-t,q+((a,t-a),))
if __name__=='__main__':
 C=defaultdict(Counter);r=[]
 for k in range(2,10):
  for q in rec(k):
   g=sum(min(a,b)>0 for a,b in q)
   if g<2:continue
   v=cir(q);C[g][v]+=1
   if g>=3 and v>=21:r.append((v,q))
 print('all eligible signed planar quotient states sorted/opposite counts and max positive circuits:',[(g,sum(z.values()),max(z),sum(b for k,b in z.items()if k>=21))for g,z in sorted(C.items())],flush=True);print('three opposite lines maximum extrema',max(v for v,q in r)if r else None,'counts',Counter((len(q),v)for v,q in r),flush=True)
 Path('nativeGraph/cal2/truePlane21.json').write_text(json.dumps(r,separators=(',',':')))

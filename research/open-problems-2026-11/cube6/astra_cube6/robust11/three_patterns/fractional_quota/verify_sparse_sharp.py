"""No solver, no producer imports. Independently regenerates ALL allowed unit rows and checks both LP certificates."""
from pathlib import Path
from fractions import Fraction as Q
from math import comb,lcm
from itertools import combinations_with_replacement
from collections import defaultdict
import json,sys
p=Path(__file__).resolve().parent
def native(c): # literal Laurent product prod(1+y X^a), no separate choice of positive coordinates
 b=len(c);g=[defaultdict(int)for _ in range(b+1)];g[0][0]=1
 for i,a in enumerate(c):
  for j in range(i+1,0,-1):
   for k,v in g[j-1].items():g[j][k+a]+=v
 return tuple(g[j][1] for j in range(1,b+1))
def forms(b,R,rem=None,pre=()):
 # enumerate all partitions of b-1 in allowed deficits d=1-c; <=R entries >=2
 if rem is None:rem=b-1
 k=b+1-len(pre);h=pre[-1] if pre else b-1
 if not rem:
  ds=pre+(0,)*k
  if sum(x>=2 for x in ds)<=R:yield tuple(1-x for x in ds)
  return
 if not k:return
 for j in range(min(rem,h),0,-1):
  if j>=2 and sum(x>=2 for x in pre)>=R:continue
  yield from forms(b,R,rem-j,pre+(j,))
def verify(file):
 o=json.loads(file.read_text());b=o['b'];R=o['r'];q=Q(o['t']);u=list(map(Q,o['dual']));dd=lcm(*(v.denominator for v in u));a=[int(v*dd)for v in u];N=[comb(b,j)for j in range(1,b)];assert sum(v*d for v,d in zip(a,N))==q*dd
 L=[Q(0)]*b
 for mark,c,strw in o['primal']:
  assert len(c)==b and sum(c)+mark==2 and all(type(x)==int and x<=1 for x in [mark]+c) and sum(x<0 for x in [mark]+c)<=R
  w=Q(strw);assert w>0
  for j,h in enumerate(native(c)):L[j]+=w*h
 assert L==N+[q]
 seen=set();norm=orbit=0
 for c in forms(b,R):
  norm+=1
  for mark in set(c):
   cc=list(c);cc.remove(mark);col=native(cc);orbit+=1;seen.add(col)
   assert sum(e*v for e,v in zip(a,col))>=dd*col[-1]
 assert len(seen)==o['columns']
 # exact bad perturbations: the primal cannot support a larger endpoint; the dual total cannot be strictly less.
 assert L[-1]<q+Q(1,10**30) and sum(v*d for v,d in zip(a,N))>(q-Q(1,10**30))*dd
 print('PASS b/R',b,R,'normal/orbit/signatures',norm,orbit,len(seen),'endpoint',q,flush=True)
if __name__=='__main__':
 for f in (list(map(Path,sys.argv[1:])) or sorted(p.glob('sparse-sharp-b*-r*.json'))):verify(f)

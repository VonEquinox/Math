"""All actual REAL 7D traces which become a true cut after two distinct edge contractions, not merely maximal ambient directions. Solve two-parameter arrangements exactly: every integer Boolean point imposes a line on the affine chart of lifts; strata are plane, line minus intersections, and rational line pairs. No quotient symmetry of a complete cover is assumed."""
from itertools import combinations
from functools import lru_cache
from math import gcd
from pathlib import Path
from collections import Counter
import sys
from seven19_double_fold import merged
from seven19_graph_transfer import E,forbidden_fold
CUBE=(1<<128)-2
cut=lambda a,b:sum(1<<s for s in range(1,128)if(s>>a^s>>b)&1)
CUT={cut(a,b)for a,b in E}
@lru_cache(None)
def chart(e,f):
 blk=merged(e,f);rep=[q[-1]for q in blk];free=[(i,q[-1])for q in blk for i in q[:-1]];assert len(free)==2 and len(blk)==6
 diag=CUBE^cut(*e);diag&=CUBE^cut(*f);cm={cut(rep[a],rep[b])&diag:i for i,(a,b)in enumerate(combinations(range(6),2))};assert len(cm)==15
 geom={}
 for a,b in combinations(rep,2):
  lines={};base=0
  for s in range(1,128):
   A,B=[((s>>i)&1)-((s>>j)&1)for i,j in free];v=1-((s>>a)&1)-((s>>b)&1)
   if not A and not B:
    if not v:base|=1<<s
   else:
    if A<0 or A==0 and B<0:A,B,v=-A,-B,-v
    l=(A,B,v);lines[l]=lines.get(l,0)|(1<<s)
  H={base}|{base|x for x in lines.values()};points=set()
  for (A,B,C),(D,F,G)in combinations(lines,2):
   den=A*F-B*D
   if not den:continue
   nx=C*F-B*G;ny=A*G-C*D
   if den<0:den,nx,ny=-den,-nx,-ny
   h=gcd(gcd(den,abs(nx)),abs(ny));points.add((nx//h,ny//h,den//h))
  for x,y,den in points:
   h=base
   for(A,B,v),mask in lines.items():
    if A*x+B*y==den*v:h|=mask
   H.add(h)
  for h in H:
   t=h&diag;assert t==cut(a,b)&diag
   if h in geom:assert geom[h]==cm[t]
   geom[h]=cm[t]
 return geom,diag,cm
def all_for(g):
 gs=[v for i,v in enumerate(E)if g>>i&1];ch=[chart(e,f)for e,f in combinations(gs,2)];diag=[v[1]for v in ch];invalid=forbidden_fold(g)+diag;H=set().union(*(q.keys()for q,_,_ in ch));H.difference_update(CUT);H=[h for h in H if all(h&f for f in invalid)]
 # Independent recognition from the physical restriction (not simply provenance of arrangement).
 T={h:tuple(c.get(h&d,-1)for _,d,c in ch)for h in H};assert all(any(t>=0 for t in v)for v in T.values());assert all((q.get(h,-1)==v[j])for h,v in T.items()for j,(q,_,_)in enumerate(ch))
 return gs,T
def stats(src):
 for q in Path(src).read_text().splitlines():
  g,n,_=map(int,q.split())
  if n<6:continue
  gs,T=all_for(g);freq=Counter(sum(a>=0 for a in v)for v in T.values());print(g,n,len(T),max(freq),sorted(freq.items()),flush=True)
if __name__=='__main__':stats(sys.argv[1])

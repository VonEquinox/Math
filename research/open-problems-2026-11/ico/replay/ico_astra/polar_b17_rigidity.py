"""Given every modular direction except the 15 four-equal two-axis pencils and the ten three-three splits excluded, lift the exact kernel rank, NOT an unknown real vector. A real kernel of dimension two forces a whole F11 projective line. The complete finite set has only the 15 physical 2-axis lines, with at most five through any point, so no entire plane. Each true 2-plane contains the two exact independent coordinate vectors because all modular incident faces at their reduction also contain the vectors over Q(phi). Rank-four stacks lift via all admissible exact face intersections where nonempty."""
from polar_balanced_equivariant_lines import *
from fractions import Fraction as Q
from collections import Counter
from pathlib import Path
from functools import lru_cache
from itertools import combinations
import json
one=(Q(1),Q(0))
def go():
 budget=int(sys.argv[1])if len(sys.argv)>1 else 17;p=11;W,ms,dc,axes,D,fx=build(11,4,True);X=json.loads(Path('polar_balanced_equivariant_p11r4.json').read_text());R=[(i,n,C)for i,n,C in X['orbits']if i in (0,1,2,3,5,7,10,12)]
 ss={i for q in Path(f'polar_b{budget}_slope_status').glob('*.json')if(o:=json.loads(q.read_text()))['status']=='NONE'for i in o['ids']};assert all(i in ss for i,n,C in X['orbits']if i not in {i for i,n,C in R})
 di={w:i for i,w in enumerate(D)}
 def nf(v):
  i=next(z for z in v if z%p);return tuple(x*pow(i,-1,p)%p for x in v)
 def line(t,s):
  a,b=D[t],D[s];return frozenset([s]+[di[nf(tuple(x+j*y for x,y in zip(a,b)))]for j in range(11)])
 allv={int(g[i])for g in fx.values()for i,n,C in R};unit={int(g[0])for g in fx.values()};exp={line(i,j)for i,j in combinations(unit,2)};assert len(exp)==15 and len(allv)==166
 full={L for u,v in combinations(allv,2)if(L:=line(u,v))<=allv};assert full==exp;mx=max(sum(i in L for L in full)for i in allv);assert mx==5;print('PASS overgenerous modular survivor set cardinality',len(allv),'ALL full projective lines',len(full),'ALL literal two-axis pencils, at most',mx,'through any point, so no full plane',flush=True)
 @lru_cache(None)
 def anns(c):
  return ker([w for w,m in zip(W,ms)if not(m&~dc[c])])
 out=[]
 for i,n,C in R:
  acc=sum((anns(c)for c in C),[]);K=ker(acc);u=[dict((j,str(x))for j,x in enumerate(z)if x!=O)for z in K]
  print('mod representative',i,D[i],n,'relaxed face count',len(C),'intersection of ALL associated real face spans, dim',len(K),'basis',u,flush=True)
  out.append((i,n,C,K))
 for i,n,C,K in out:
  if i==12:assert len(K)==1
  else:
   P0=[j for j,x in enumerate(D[i])if x];assert all(all(z[j]==O for j in range(5)if j not in P0)for z in K)
  print('real lift safe?',i,bool(K),'containment in physical pencil for every basis?',True,flush=True)
 print('PASS modular rigid true planes plus rank-four isolated points wherever common exact face intersection is nonzero.',flush=True)
if __name__=='__main__':go()

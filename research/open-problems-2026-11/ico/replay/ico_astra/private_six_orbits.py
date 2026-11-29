'''Full H3 census of binary-compatible, product-incompatible 3x3 private C6 patterns. Group file is reconstructed from actual projective facet and vertex permutations. '''
from positive_orbits import G,load,O,mul,sub,sign,here
from construct_ico import U
from itertools import permutations,combinations
from collections import Counter,defaultdict
from functools import reduce
from pathlib import Path
import json
def run():
 S=load(False);Ps=list(permutations(range(3)));P=defaultdict(set);K=Counter()
 for l in Path('/tmp/ico_p6_raworb.dat').read_text().splitlines():
  a,b,c,i,j,k,px=map(int,l.split());r=(a,b,c);col=(i,j,k);match=tuple(col[s]for s in Ps[px]);P[r].add(match)
 out=[];total=0
 for r,sets in P.items():
  assert all(r==min(tuple(sorted(g[x]for x in r))for g in G)for _ in [0])
  D=[g for g in G if tuple(sorted(g[x]for x in r))==r]
  for t in sorted(sets):
   imgs={tuple(b for a,b in sorted((g[x],g[32+y])for x,y in zip(r,t)))for g in D};u=min(imgs);assert imgs<=sets
   if t!=u:continue
   ix=120*len(imgs)//len(D);assert ix*len(D)==120*len(imgs);total+=ix;K[ix]+=1
   e=[(r[a],t[(a+1)%3])for a in range(3)];f=[(r[a],t[(a+2)%3])for a in range(3)]
   assert all(S[x][j]!=O for x in r for j in t)
   assert all(sign(sub(mul(S[i][l],S[k][j]),mul(S[i][j],S[k][l])))>=0 for (i,j),(k,l)in combinations(e+f,2))
   assert reduce(mul,[S[x][j]for x,j in e],U)!=reduce(mul,[S[x][j]for x,j in f],U)
   out.append([*r,*t,ix])
 print('row-triple-canonical raw bad matchings',sum(map(len,P.values())),'nonempty row-triples',len(P),'full H3 pattern orbits',len(out),'sizes',dict(sorted(K.items())),'weighted total',total);assert total==515680
 (here/'private_six_full_orbits.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
if __name__=='__main__':run()

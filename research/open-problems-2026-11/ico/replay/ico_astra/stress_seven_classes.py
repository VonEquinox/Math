"""Exact seven-cell cyclic support orbit census, using 15 known projective stress directions and free choice of each antipodal sign. A coloop of the projective restriction must be doubled physically; every other physical singleton lies in an actual circuit."""
from positive_orbits import G,vs,here
from construct_ico import neg
from itertools import combinations,product
from collections import Counter
from gale_partial_deformation import info
from left_fiber import ref
import json,sys
from functools import lru_cache
def go(k=7):
 S,B,A,K=info();A0={i:next(j for j in range(30)if vs[j]==tuple(neg(y)for y in vs[i]))for i in range(30)};rep=[i for i in A0 if i<A0[i]];ix={i:j for j,i in enumerate(rep)};cir=json.loads((here/'gale_partial_stress_circuits.json').read_text());gen=[sum(1<<ix[i]for i in d)for v in cir.values()for d in v];co=[0]*(1<<15)
 for v in gen:co[v]=v
 for i in range(15):
  for a in range(1<<15):
   if a>>i&1:co[a]|=co[a^(1<<i)]
 C=set();stats=Counter()
 for t in range(k//2+1):
  for a in combinations(range(15),k-t):
   mask=sum(1<<i for i in a);col=mask&~co[mask];is0=[i for i in a if col>>i&1];rs=[i for i in a if not col>>i&1]
   for extra in combinations(rs,t-len(is0)) if t>=len(is0)else ():
    doubles=set(is0)|set(extra);singles=[i for i in a if i not in doubles];base=sum((1<<rep[i])|(1<<A0[rep[i]])for i in doubles);C.update(base|sum(1<<s for s in q)for q in product(*[(rep[i],A0[rep[i]])for i in singles]))
    stats[t]+=1<<len(singles)
 raw=sum(stats.values());R=[]
 @lru_cache(None)
 def rank(q):return len(ref([K[j]for j in q])[0])
 while C:
  m=next(iter(C));d=[i for i in range(30)if m>>i&1];o={sum(1<<g[32+j]for j in d)for g in G};assert o<=C;C-=o;a=min(o);D=[i for i in range(30)if a>>i&1];rk=rank(tuple(sorted({min(j,A0[j])for j in D})));R.append((a,len(o),rk,D))
 assert sum(z[1]for z in R)==raw;R.sort();(here/f'gale_stress{k}_orbit_list.dat').write_text(''.join(str(w)+' '+str(r)+' '+' '.join(map(str,d))+'\n'for a,w,r,d in R))
 print('missing',k,'complete: raw',raw,'H3 orbits',len(R),'by rank',Counter(r for a,w,r,d in R),'by number antipodal double (raw)',stats,flush=True)
if __name__=='__main__':go(int(sys.argv[1])if len(sys.argv)>1 else 7)

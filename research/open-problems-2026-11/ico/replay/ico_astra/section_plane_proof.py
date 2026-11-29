"""Independent inscribed-section obstruction via Lorentz orthogonality. Exact cubatures only; enumerate planar strips first."""
from section_grid_data import *
from collections import defaultdict,Counter
from itertools import combinations,permutations

def run():
 P=set()
 for i,j,k in combinations(range(30),3):
  n=cross(diff(vs[j],vs[i]),diff(vs[k],vs[i]));P.add(tuple(h for h in range(30)if dot(n,diff(vs[h],vs[i]))==O))
 pn=[set(p)for p in sorted(P) if len(p)>=5];quads={tuple(t)for p in pn for t in combinations(sorted(p),4)}|{tuple(p)for p in P if len(p)==4};assert len(quads)==2235
 def masks(q):return {sum(1<<i for i in m)for p in pn if len(p)>=q for m in combinations(p,q)}
 Q=masks(6);K=masks(5);N=30;all0=(1<<N)-1;R=[[]for i in range(N)];cols=[[]for i in range(N)]
 for q in Q:
  for i in range(30):
   if q>>i&1:R[i].append(q)
 nr=0;withtrans=0;grid=False
 def scan(used,rows):
  nonlocal nr,withtrans,grid
  if used!=all0:
   left=all0^used;i=(left&-left).bit_length()-1
   for q in R[i]:
    if not(q&used):scan(used|q,rows+[q])
   return
  nr+=1;valid=[c for c in K if all((q&c).bit_count()==1 for q in rows)]
  if len(valid)<6:return
  for h in range(30):cols[h]=[p for p in valid if p>>h&1]
  def finish(t,chosen):
   nonlocal withtrans,grid
   if t==all0:
    withtrans+=1
    E=[[((r&c)&-(r&c)).bit_length()-1 for c in chosen]for r in rows]
    if all(tuple(sorted((E[i][j],E[h][j],E[i][g],E[h][g])))in quads for i,h in combinations(range(5),2)for j,g in combinations(range(6),2)):grid=True;print('grid',E,flush=True)
    return
   x=all0^t;i=(x&-x).bit_length()-1
   for p in cols[i]:
    if not(t&p):finish(t|p,chosen+[p])
  finish(0,[])
 scan(0,[]);assert not grid;print('independent planar-strip check: coplanar 6-sets',len(Q),'coplanar 5-sets',len(K),'five-row partitions cover all 30',nr,'also six transverse planar five-strips',withtrans,'full rectangular coplanarity',grid,flush=True)
if __name__=='__main__':run()

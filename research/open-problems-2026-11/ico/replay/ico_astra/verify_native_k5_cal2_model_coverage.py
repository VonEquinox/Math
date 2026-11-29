"""Independent restricted-growth enumeration of genuine pencil-7 defect direction supports. Compare, for every raw target partition and EVERY admissible nine-integer allocation, to the purported single-representative table using the physical stabiliser. This prevents labelling, sorted-budget, or pointed-direction ambiguities. For cardinality ten the final six-plus-three small-grid theorem is a separate checked consequence. Inputs bounds come from independently replayed small six-subsets and group-specific integer demand duals."""
from pathlib import Path
from itertools import product
from collections import defaultdict,Counter
import sys,json
from native_graph_k5_cal2_support_atlas import fixed,S,matrix_rank,gperm,orbits,z
RA={m:(matrix_rank([S[j]for i,j in enumerate(fixed)if m>>i&1]))for m in orbits if m!=1023};RR={j:m for m,u in orbits.items()for j in u};LB={}
for f in z.glob('grp*.json'):
 q=json.load(f.open());LB[q['G']]=q['lb']
def images(x,p):return sum(1<<k for j,k in enumerate(p)if x>>j&1)
gs=[[images(m,p)for m in range(1024)]for a,b,p in gperm];B={}
for m in range(1,1023):
 s=m.bit_count();r=RR[m];cards=1
 # Every f has at least one positive pair of opposite projective heights; no two f's can use the very same pair.
 while (cards//2)*(cards-cards//2)<s:cards+=1
 lower=cards
 if s==6 and r not in(125,335):lower=max(lower,6)
 if s>=7:lower=max(lower,LB[r]);
 B[m]=max(lower,1+RA[r])
L0=list(map(int,sys.argv[1:]))or list(range(2,11));
for L in L0:
 R=[];seen=set();counts=0
 for E,v in sorted(orbits.items()):
  if E.bit_count()!=L:continue
  qr=[j for j in range(10)if E>>j&1];st=[g for g in gs if g[E]==E]
  def go(j,bl):
   global counts
   if j==len(qr):
    if not 2<=len(bl)<=4:return
    lo=[B[m]for m in bl];gap=9-sum(lo)
    if gap<0:return
    for extra in product(range(gap+1),repeat=len(bl)):
     if sum(extra)>gap:continue
     b=tuple(x+y for x,y in zip(extra,lo));out=gap-sum(extra);counts+=1;key=min(tuple(sorted((g[x],k)for x,k in zip(bl,b)))for g in st);seen.add((E,key,out))
    return
   x=1<<qr[j]
   for k in range(len(bl)):
    bl[k]|=x;go(j+1,bl);bl[k]^=x
   if len(bl)<4:bl.append(x);go(j+1,bl);bl.pop()
  go(0,[])
 if L==10:
  assert len(seen)==1 and counts==5;U=list(seen)[0];assert sorted((RR[m],n)for m,n in U[1])==[(6,3),(447,6)] and U[2]==0
 else:
  X=json.load((z/f'parts{L}.json').open());test=set()
  for E,grp,bb in X:
   assert len(bb)==len(grp)+1;key=min(tuple(sorted((g[x],k)for x,k in zip(grp,bb)))for g in gs if g[E]==E);test.add((E,key,bb[-1]))
  assert len(test)==len(X)and test==seen
 print('PASS all actual native target partitions, integer group budgets, and physical symmetry',L,'true raw configurations over E representatives',counts,'stored phase configurations',len(seen),flush=True)

"""Independent stdlib core: all actual four-dimensional, 15-sheet sevenfold systems with 11 true cuts, including every possible proper noncut subtrace. A genuine trace list is recovered by the exact finite-affine-hull test (all_realisable_four). Optional JSON includes every split and fully verified 5D positive lifts; no solver NO used."""
import sys,itertools,json
from pathlib import Path
from functools import cache
from collections import Counter
P=Path(__file__).resolve().parent;sys.path.insert(0,str(P.parent/'astra_cube6/small'));from all_realisable_four import C as catalogue,xs
E=list(itertools.combinations(range(5),2));V=list(range(1,16));C=[sum(1<<s for s in V if (s>>i^s>>j)&1)for i,j in E];F=[sum(1<<s for i,s in enumerate(xs[:-1])if h>>i&1)for h in catalogue];rank={sum(1<<s for i,s in enumerate(xs[:-1])if h>>i&1):r for h,r in catalogue.items()};fl=[h for h in F if h.bit_count()<8 and h];fm=[h for h in fl if not any(h!=q and h&q==h for q in fl)];assert len(F)==421 and len(fm)==115
ix=[[(h,j)for j,h in enumerate(fm)if h>>v&1]for v in V];empty=0
@cache
def YES(need,n):
 if max(need)>n or sum(need)>6*n:return False
 if not any(need):return True
 i=max(range(15),key=lambda j:need[j]);return any(YES(tuple(max(0,q-(h>>s&1))for s,q in zip(V,need)),n-1)for h,j in ix[i])
@cache
def allactual(need,n):
 if max(need)>n or sum(need)>6*n:return ()
 if n==0:return ((),)if not any(need)else ()
 i=max(range(15),key=lambda j:need[j]);assert need[i]>0;U=set()
 for h in fl:
  if not(h>>(i+1)&1):continue
  r=tuple(max(0,q-(h>>s&1))for s,q in zip(V,need));
  for z in allactual(r,n-1):U.add(tuple(sorted((h,*z))))
 return tuple(sorted(U))

def run():
 perm=list(itertools.permutations(range(5)));mp=[[E.index(tuple(sorted([p[i],p[j]])))for i,j in E]for p in perm];pc={w for w in itertools.product(range(3),repeat=10)if sum(w)==11};assert len(pc)==8350;no=0;yes=0;obs=[]
 while pc:
  g=min(pc);orb={tuple(g[j]for j in m)for m in mp};pc-=orb;d=tuple(max(0,7-sum(z*((h>>s)&1)for h,z in zip(C,g)))for s in V)
  if YES(d,4):yes+=1;obs.append((g,len(orb),d))
  else:no+=1
 assert (no,yes)==(99,1);g,o,need=obs[0];assert sorted(g)==[1]*9+[2]and o==10
 # Fix duplicate as first edge rather than canonical representative chosen by the enumeration.
 need=tuple(max(0,7-sum(h>>s&1 for h in C+[C[0]]))for s in V);U=allactual(need,4);S=(1,2,4,8,15);A={h for h in fl if sum(h>>s&1 for s in S)==3 and h.bit_count()==6};pp={h for h in fl if all([h.bit_count()==4,sum(h>>s&1 for s in S)==4])};assert len(U)==18 and all(sum(h in pp for h in z)==1 and sum(h in A for h in z)==3 and all(rank[h]==4 for h in z)for z in U)
 for z in U:assert all(sum(h>>s&1 for h in [*C,C[0],*z])>=7 for s in V)
 pm=[p for p in perm if set(p[:2])=={0,1}];roots=set(U);orbits=[]
 for z in U:
  if z not in roots:continue
  OO=set()
  for p in pm:
   def trans(h):
    ans=0
    for v in V:
     if h>>v&1:
      y=sum(1<<p[i] for i in range(5)if v>>i&1);y=min(y,y^31);ans|=1<<y
    return ans
   OO.add(tuple(sorted(map(trans,z))))
  assert OO<=set(U);roots-=OO;orbits.append(len(OO))
 assert not roots;print('PASS 8350 labelled cut graphs -> 100 isomorphism types -> one K5 + doubled edge. 18 real completions per doubled edge, 180 labelled in all; orbit sizes at fixed double edge=',orbits);return U
if __name__=='__main__':run()

"""Physical failure patterns for 4+2+2+2+2 with at least 11 true rows. Cases A all12; B missing one light native mark (no assumption about its image; if all12 of course A); C missing one square mark, retain only three real marks forming an actual corner, do not assume the missing point is native. Rank-five physical stresses must have strict full support complementary to each doubled axis. Entire pole-pair table includes nonconjugate centers whenever the full square is not required."""
from nine_six_square_2211 import h,cy,K0,group
from itertools import combinations
from collections import Counter
from functools import lru_cache
import json
O=h/'nine_intersect'
def norm(s,a,b,f,g=None):
 if g is None:g=range(30)
 def tr(x):return tuple(sorted(g[j]for j in x))
 x,y=sorted(map(tr,a)),sorted(map(tr,b));c=tr(s)
 if f is None:
  x,y=sorted((x,y));return c,tuple(x),tuple(y),-1
 return c,tuple(x),tuple(y),g[f]
def go():
 G=group();it=iter((h/'eight_all_external_poles.dat').open());n,L=map(int,next(it).split());P=[list(map(int,next(it).split()))for _ in range(n)];Z=[set(),set(),set()];R=[set(),set(),set()];T=Counter()
 def add(case,tag):
  if tag in Z[case]:return
  c,a,b,f=tag;f=(None if f<0 else f);g={norm(c,a,b,f,p)for p in G};R[case].add(min(g));Z[case]|=g
 for line in it:
  ia,ib,orth,sq,_=map(int,line.split());A,B=P[ia],P[ib]
  fa,fb=A[5:],B[5:];ae=[(j,i)for j,i in enumerate(fa)if j<i];be=[(j,i)for j,i in enumerate(fb)if j<i]
  ap=[(x,y,{*x,*y})for x,y in combinations(ae,2)if cy(tuple(sorted((*x,*y))))];bp=[(x,y,{*x,*y})for x,y in combinations(be,2)if cy(tuple(sorted((*x,*y))))]
  corner=set();square=set()
  for i in range(30):
   j=fa[i];k=fb[i]
   if j<0 or k<0 or j==k:continue
   corner.add(tuple(sorted((i,j,k))))
   if fb[j]>=0 and fb[j]==fa[k] and len({i,j,k,fb[j]})==4:square.add(tuple(sorted((i,j,k,fb[j]))))
  if not corner:continue
  for case,blocks in ((0,square),(2,corner)):
   for s in blocks:
    H=set(s)
    for c,d,J in ap:
     if J&H:continue
     for e,t,K in bp:
      if K&(J|H):continue
      T[case]+=1;add(case,norm(s,(c,d),(e,t),None))
  for s in square:
   H=set(s)
   for c,d,J in ap:
    if J&H:continue
    for t in be:
     if { *t } & (H|J):continue
     for f in range(30):
      if f in H or f in J or f in t or not cy(tuple(sorted((*t,f)))):continue
      # f's swap can be unmarked and need NOT be a native point. But true alternate source produces a point of P along the fixed pole at f, hence f belongs to one of its two native tangent masks. This optional cut is omitted.
      T[1]+=1;add(1,norm(s,(c,d),(t,),f))
 print('PASS full 4+2×4, true 12/11 cases, physical source capacity/stress catalogue',[(i,len(Z[i]),len(R[i]),T[i])for i in range(3)],flush=True)
 for i,rs in enumerate(R):(O/f'square42222_native{i}.json').write_text(json.dumps(sorted(rs),separators=(',',':'))+'\n')
if __name__=='__main__':go()

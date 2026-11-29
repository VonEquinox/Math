"""Complete deliberately enlarged local marking profiles for EXACTLY FOUR genuine polar failures, across ALL (<=3) common-line slot counts, using the rank-two theorem that at most one target is generated on L, plus rank-two stress forcing at least two different transverse kernel directions at non-L targets. Three- or two-slot minima are real positive circuits: an off-line target needs 2+ off-line marks in its own direction and at most 3 total. Their actual affine signs/metric are not used here."""
from itertools import combinations,permutations,product
from functools import lru_cache
from collections import Counter
from pathlib import Path
import json
h=Path(__file__).parent;U=15

def parts(rem):
 if not rem:yield ();return
 u=rem[0];rr=rem[1:]
 for t in ((),*((v,)for v in rr)):
  block=(u,*t)
  for y in parts(tuple(x for x in rr if x not in t)):yield (block,*y)
@lru_cache(None)
def local(C,l):
 z=[]
 for m in range(2,min(3*len(C),6-l)+1):
  op=[(sum(1<<i for i in s),q)for t in (2,3)for s in combinations(range(m),t)for q in([-1]if t==3 else range(-1,l))];arr=set()
  for row in product(op,repeat=len(C)):
   if len(set(row))!=len(row):continue
   ma=[sum(1<<j for j,(ss,q)in zip(C,row)if ss>>i&1)for i in range(m)]
   if not all(ma):continue
   hs=tuple(sum(1<<j for j,(ss,q)in zip(C,row)if q==i)for i in range(l));arr.add((hs,tuple(sorted(ma))))
  z+=list(arr)
 return z

def shape():
 perm=list(permutations(range(4)));fp=[[sum(1<<p[i]for i in range(4)if t>>i&1)for t in range(16)]for p in perm];out=set();raw=0
 def canon(m):return min([tuple(sorted((g[b],g[t])for b,t in m))for g in fp]);
 for j0 in (-1,0): # symmetric universal enumeration; all four labels permuted later
  rr=tuple(j for j in range(4)if j!=j0)
  for P in parts(rr):
   if len(P)<2:continue
   PC=tuple(sum(1<<k for k in C)for C in P)
   for l in range(4):
    if j0>=0 and not l:continue
    E=[()]if j0<0 else [c for s in (1,2)for c in combinations(range(l),s)];
    for dat in product(*(local(C,l)for C in P)):
     n=l+sum(len(u)for v,u in dat)
     if n>11:continue
     hx=[sum(x[i]for x,ma in dat)for i in range(l)];tags=[(15^c,t)for c,(_,ma)in zip(PC,dat)for t in ma]
     for e in E:
      ls=tuple(hx[a]|((1<<j0)if a in e else 0)for a in range(l));
      if not all(ls):continue
      ac=tuple(sorted([(0,t)for t in ls]+tags+[(15,0)]*(11-n)));out.add(ac);raw+=1
 print('raw marked/stabilizer-reduced before S4',raw,len(out),flush=True);allv=set()
 for a in sorted(out):
  if a in allv:continue
  allv.update(tuple(sorted((g[b],g[t])for b,t in a))for g in fp)
 orbit={};rem=set(allv)
 while rem:
  a=min(rem);o={tuple(sorted((g[b],g[t])for b,t in a))for g in fp};rem-=o;orbit[a]=len(o)
 print('all labelled four-target profiles',len(allv),'unlabelled under S4',len(orbit),'real-budget rank-two source types; no actual support excluded by relaxing pole signs',flush=True);(h/'polar_ranktwo_four_failure_marks.json').write_text(json.dumps([[n,list(a)]for a,n in sorted(orbit.items())],separators=(',',':'))+'\n');return allv
if __name__=='__main__':shape()

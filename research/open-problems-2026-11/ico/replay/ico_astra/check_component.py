"""Independent exhaustive one-label-replacement graph in maximal ordinary covers.
Compares all missing cell row/column shores, verifies each reachable cover, checks H3 translates."""
from near_symmetric_support import *
from functools import lru_cache
from collections import deque,Counter
DM=[sum(1<<j for x,j in D if x==i)for i in range(32)];CM=(1<<30)-1
def shore(c):return sum(1<<i for i,v in enumerate(DM)if not v&c)
@lru_cache(None)
def options(a,c):
 b=CM;r=shore(c)
 for i in range(32):
  if a>>i&1:b &= ~DM[i]
 assert b&c==c
 # independent column-subsets recursion: first enumerate choices for optional columns in b.<
 # For few rows restricted by c, enumerate their intersections; if fewer optional columns, enumerate them all and test closure.
 ex=b&~c
 def close(C):
  R=shore(C);B=CM
  for i,d in enumerate(DM):
   if R>>i&1:B&=~d
  return B
 if ex.bit_count()<=14:
  sub=ex;res=set()
  while True:
   m=close(c|sub);assert m&c==c and not m&~b;res.add(m)
   if not sub:break
   sub=(sub-1)&ex
 else:
  res={b}
  for i in range(32):
   if r>>i&1:res|={v&~DM[i]for v in res}
  assert all(close(v)==v for v in res)
 return sorted(res)

def explore(path,cap=3000):
 st=Path(path).read_text().splitlines();base=tuple(sorted(int(row.split()[1])for row in st[1:]));seen={base:0};q=deque([base]);prof=Counter();core=Counter();orb=Counter();arc=0;worst=10**9;ex=None
 while q and len(seen)<=cap:
  r=q.popleft();d=seen[r];ro=[shore(b)for b in r];mask=[sum(1<<l for l,(a,b)in enumerate(zip(ro,r))if (a>>i&1) and (b>>j&1))for i,j in E];assert all(mask)
  rr=[0]*11;cc=[0]*11;private=0
  for e,v in zip(E,mask):
   if v&(v-1):continue
   k=v.bit_length()-1;i,j=e;rr[k]|=1<<i;cc[k]|=1<<j;private+=1
  fails=sum((mask[x]|mask[y]).bit_count()<2 for x,y in strict);prof[fails]+=1;core[private]+=1
  if fails<worst:worst=fails;ex=r
  for k in range(11):
   for c in options(rr[k],cc[k]):
    if c==r[k]:continue
    arc+=1;u=tuple(sorted((*r[:k],*r[k+1:],c)));assert len(set(u))==11
    if u not in seen:seen[u]=d+1;q.append(u)
 if q:
  print('TRUNCATED',len(seen));return
 allcopies=set();component=set(seen);dist=Counter(seen.values())
 for g,h in Gtab:
  C=frozenset(tuple(sorted(action(h,b)for b in r))for r in seen);allcopies.add(C)
 union=set().union(*allcopies);assert len(union)==len(seen)*len(allcopies);stats={'covers_in_component':len(seen),'directed_edges':arc,'distance_from_seed':dict(dist),'strict_failure_histogram':dict(prof),'private_histogram':dict(core),'geometric_component_copies':len(allcopies),'distinct_covers_across_translates':len(union),'min_strict_failures':worst,'best_columns':ex,'status':'exact maximal-cover component only'};print(stats,flush=True);return stats
if __name__=='__main__':
 out=explore(sys.argv[1],int(sys.argv[2])if len(sys.argv)>2 else 3000)
 if out: (here/(Path(sys.argv[1]).stem+'_component.json')).write_text(json.dumps(out)+'\n')

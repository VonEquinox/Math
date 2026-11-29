from audit_nonsym import *
import random
from functools import lru_cache
B=[sum(1<<j for i,j in D if i==h)for h in range(32)];Srows=[sum(1<<j for j,v in enumerate(row)if v!=O)for row in S];LIM=(1<<30)-1
def by_col(c):
 a=sum(1<<i for i,b in enumerate(B)if not b&c);return by_row(a)
def by_row(a):
 c=LIM
 for i in range(32):
  if a>>i&1:c&=~B[i]
 a=sum(1<<i for i,b in enumerate(B)if not b&c);return a,c
h=Path(sys.argv[1]);z=h.read_text().splitlines();r=tuple(tuple(map(int,q.split()))for q in z[1:]);seen={r};unseen=[r];rng=random.Random(717);best=100000
def stab(rr):return sum(tuple(sorted((action(g,a),action(h,b))for a,b in rr))==tuple(sorted(rr))for g,h in Gtab)
@lru_cache(maxsize=10000)
def neighbors(a,b):return set(by_row(a^(1<<i))for i in range(32))|set(by_col(b^(1<<j))for j in range(30))
for it in range(1200):
 if not unseen:break
 rr=unseen.pop(rng.randrange(len(unseen)));ex=[]
 for l,(a,b) in enumerate(rr):
  needed=[]
  for i,row in enumerate(Srows):
   for k,(u,v) in enumerate(rr):
    if l!=k and u>>i&1:row&=~v
   if row:needed.append((i,row))
  for u,v in neighbors(a,b):
   if (u,v)==(a,b) or any(not(u>>i&1) or row&~v for i,row in needed):continue
   nn=rr[:l]+((u,v),)+rr[l+1:]
   if nn in seen:continue
   seen.add(nn);unseen.append(nn)
   if stab(nn)==1:
    out=check(nn);score=out['violated_refined_pairs'];
    if score<best:
     best=score;(here/'full_freestanding_joint_core.json').write_text(json.dumps(out)+'\n');print('trivial geometric stabilizer, score',score,'explored',it,len(seen),flush=True)
 if it%100==0:print('vertices',it,'seen',len(seen),'frontier',len(unseen),flush=True)
print('DONE BFS t',it,'number of solutions seen',len(seen),'single flip full-support ordinary family',flush=True)

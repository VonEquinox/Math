"""All models with at most TWO actual L slots and exactly THREE transverse opposite-source pairs: either three mixed directions with one simple pair each (SSS) or two directions carrying 2+1 pairs (DS, the virtual double comes from the three true raw sources 1-vs-2). Signed-line compatibility is a safe first sieve irrespective of scalar coordinate values. Allows two opposite virtual slots on one marked edge only in the shared-raw group. Both groups / all three pairs are necessary, by the previous two-pair obstruction."""
from polar_r2_three_line_cores import *
from itertools import permutations,combinations,product
from functools import lru_cache
def groups(mode):return ((2,),(3,),(4,))if mode=='SSS'else((2,3),(4,))
@lru_cache(None)
def menu(k,mode):
 G=groups(mode);ps=[tuple(p)+q for p in permutations(range(2))for q in(permutations(range(2,5))if mode=='SSS'else[(2,3,4),(3,2,4)])];tab=set()
 for s in product((-1,0,1),repeat=5):
  E=[1<<j for j in range(5)if not s[j]]+[1<<i|1<<j for i,j in combinations(range(5),2)if s[i]*s[j]==-1 and(i<2 or any(i in z and j in z for z in G))]
  for cs in combinations(E,k):
   if sum(not(c&28)for c in cs)>1 or any(not any(c&(1<<i)for c in cs)for i in range(2,5)):continue
   # No singleton physical stress after assessing any truly used mixed direction. For SSS with 3 mixed lines one can safely assume all three pairs are marked: if only <=2 simple pairs then earlier square exclusion, even allowing all other labels arbitrary Γ_K.
   if any(sum(not(c&sum(1<<i for i in z))for c in cs)<2 for z in G):continue
   tab.add(tuple(sorted(cs)))
 out=[]
 while tab:
  z=min(tab);o={tuple(sorted(bit(v,p)for v in z))for p in ps};assert o<=tab;tab-=o;out.append(z)
 return out
def canon(m,mode):return tuple(sorted(m[:2])+sorted(m[2:]))if mode=='SSS'else tuple(sorted(m[:2])+sorted(m[2:4])+m[4:])
def test(k,mode):
 S,A,iz,I=info();cols=[(1<<30)-1-x for x in iz];allr=dd([],'/tmp/ico_polar_dd')[0];pm=menu(k,mode);print('model',mode,'k',k,'marked-graph orbits',len(pm),flush=True);out=[]
 for K,o in reps(k):
  G0=set(tuple(K.index(g[j])for j in K)for g in G if {g[j]for j in K}==set(K));rm=[0]*(1<<k)
  for m in range(1,1<<k):
   t=sum(1<<K[q]for q in bits(m))
   for r,c in allr:
    if not(t&~c):rm[m]|=r
  @lru_cache(None)
  def conflicts(i,j,x):return sum(1<<b for b in range(30)if sign(sub(mul(S[x][K[i]],S[b][K[j]]),mul(S[x][K[j]],S[b][K[i]])))>0)
  allp={canon([sum(1<<pi[a]for a,c in enumerate(p)if c>>z&1)for z in range(5)],mode)for p in pm for pi in permutations(range(k))};nof=len(allp);ds=Counter();fp=[]
  while allp:
   p=min(allp);o0={canon([bit(m,g)for m in p],mode)for g in G0};assert o0<=allp;allp-=o0;rs=[rm[c]for c in p];pr=[[]for _ in p];ok=True
   for a,j in enumerate(K):
    ls=[u for u,m in enumerate(p)if m>>a&1];assert 1<=len(ls)<=2
    if any(not rs[l]for l in ls)or any(cols[j]&~(rs[ls[0]]|(rs[ls[1]]if len(ls)==2 else 0))for _ in[0]):ok=False;break
    for l in ls:pr[l].append((a,cols[j]&~(rs[sum(ls)-l]if len(ls)==2 else 0)))
   if not ok:ds['miss']+=len(o0);continue
   if any(any(any(conflicts(u,v,i)&b for i in bits(a))for (u,a),(v,b)in combinations(row,2))for row in pr):ds['pair']+=len(o0);continue
   ds['ok']+=len(o0);fp.append((p,len(o0)))
  print('target K',K,'physical orbit',o,'unique per actual set',nof,'status',dict(ds),'survive physical reps',len(fp),flush=True);out.append([K,o,nof,dict(ds),fp])
 (h/f'polar_r2_2l3_{mode}_{k}.json').write_text(json.dumps(out,separators=(',',':'))+'\n');print('FINAL model',mode,'k',k,'phys colored',sum(o*n for K,o,n,d,a in out),'surviving',sum(o*d.get('ok',0)for K,o,n,d,a in out),'H3 reps',sum(len(a)for K,o,n,d,a in out),flush=True)
if __name__=='__main__':
 for k in (6,5,4):test(k,sys.argv[1])

"""Exactly 3 real sources on the common line of a 6D width-eleven polar model of total residual rank two. Budget18 for its balanced four-section forces exactly two independent transverse antipodal pairs. Contract those pairs to two distinct labelled virtual slots (their images/heights may coincide) and mark each genuinely failed physical column on a minimal positive circuit of this signed line. Enumerate all irredundant marks; two virtuals can never jointly supply a single nonline-generated failed target. Envelopes and private/cross checks only on the actual marked columns, never optional incidences."""
from pathlib import Path
from functools import lru_cache
from itertools import permutations,combinations,product
from collections import Counter
from polar_partial_gamma import info
from polar_capacity_census import reps
from polar_dd_audit import S,dd
from polar_rankone_four_line import O,sign,sub,mul,ref,ker
from positive_orbits import G
import json,sys
h=Path(__file__).resolve().parent
def bit(m,p):return sum(1<<p[j]for j in range(len(p))if m>>j&1)
def bits(m):return [j for j in range(m.bit_length())if m>>j&1]
@lru_cache(None)
def menus(k):
 M=set()
 for x in product((-1,0,1),repeat=5):
  E=[1<<j for j in range(5)if not x[j]]+[1<<i|1<<j for i,j in combinations(range(5),2)if x[i]*x[j]==-1 and not(i>=3 and j>=3)]
  for a in combinations(E,k):
   if sum(not(t&24)for t in a)>1:continue
   n=[sum(bool(t&(1<<u))for t in a)for u in (3,4)]
   if min(n)==0 or max(n)>k-2:continue
   M.add(tuple(sorted(a)))
 G5=[list(p)+list(w)for p in permutations(range(3))for w in permutations([3,4])]
 out=[]
 while M:
  e=min(M);o={tuple(sorted(bit(a,p)for a in e))for p in G5};assert o<=M;M-=o;out.append(e)
 return out
@lru_cache(None)
def group(k):return tuple(reps(k))
def trial(k):
 S,A,iz,I=info();cols=[(1<<30)-1-x for x in iz];allr=dd([],'/tmp/ico_polar_dd')[0];P=menus(k)
 print('k',k,'true five-core signed mark types up to S3*S2, both mixed directions used, no singleton radial contraction:',len(P),P if k==6 else '',flush=True)
 pos=lambda t: sum(1<<k for k in range(5)if t>>k&1)
 W=[]
 for K,orb in group(k):
  g0=[g for g in G if {g[j]for j in K}==set(K)]
  gidx=tuple(sorted(set(tuple(K.index(g[j])for j in K)for g in g0)))
  masks=[0]*(1<<k)
  for e in range(1,1<<k):
   D=sum(1<<K[b]for b in bits(e));m=0
   for r,c in allr:
    if not(D&~c):m|=r
   masks[e]=m
  bad={}
  for i,j in permutations(range(k),2):
   a,b=K[i],K[j];bad[i,j]=[sum(1<<u for u in range(30)if sign(sub(mul(S[t][a],S[u][b]),mul(S[t][b],S[u][a])))>0)for t in range(30)]
  lasts=set();tot=Counter()
  for q in P:
   for pi in permutations(range(k)):
    M=[sum(1<<pi[i]for i,u in enumerate(q)if u>>s&1)for s in range(5)]
    fam=tuple(sorted(M[:3])+sorted(M[3:]));lasts.add(fam)
  pend=set(lasts);passed=[]
  while pend:
   fam=min(pend);o={tuple(sorted(bit(m,p)for m in fam[:3])+sorted(bit(m,p)for m in fam[3:]))for p in gidx};assert o<=pend;pend-=o;ct=len(o);tot['raw']+=ct
   rs=[masks[m]for m in fam]
   if any(not r for r,m in zip(rs,fam)if m):tot['empty']+=ct;continue
   pr=[[]for _ in range(5)];badflag=False
   for u,j in enumerate(K):
    ls=[i for i,m in enumerate(fam)if m>>u&1];assert 1<=len(ls)<=2
    if len(ls)==1:
     v=ls[0]
     if cols[j]&~rs[v]:badflag=True;break
     pr[v].append((u,cols[j]))
    else:
     v,w=ls
     if cols[j]&~(rs[v]|rs[w]):badflag=True;break
     pr[v].append((u,cols[j]&~rs[w]));pr[w].append((u,cols[j]&~rs[v]))
   if badflag:tot['cover']+=ct;continue
   if any(any(any(bad[u,v][t]&s for t in bits(r))for (u,r),(v,s)in combinations(a,2))for a in pr):tot['private']+=ct;continue
   tot['pass']+=ct;passed.append([fam,ct])
  print('K',K,'underlying physical orbit',orb,'raw distinct',dict(tot),'surviving H3 reps',len(passed),flush=True);W.append([K,orb,dict(tot),passed])
 (h/f'polar_r2_3line_cores{k}.json').write_text(json.dumps(W,separators=(',',':'))+'\n')
 print('PASS local coverage of every 5-core signed circuit stack',k,'surviving physical marked families with multiplicity',sum(r*s.get('pass',0)for D,r,s,ok in W),'total raw modulo source relabelling',sum(r*s['raw']for D,r,s,ok in W),flush=True)
if __name__=='__main__':
 for sk in sys.argv[1:]or[6,5,4]:trial(int(sk))

"""All possible exceptional 5D restrictions of a maximal 6D total-deficit-two cover with a doubled cut.
/// 5D weights >=43; remaining 24 restricted traces are necessarily unit. All mask equations native."""
from five_two import *
import json
def mask(A,d,n):
 return sum(1<<s for s in range(1,1<<n)if sum(A[i]for i in range(n)if s>>i&1)==d)
def trmask(h,g):return sum(1<<g[s]for s in range(1,32)if h>>s&1)
def prepare():
 c=set();ww=lambda s:(10,2,1)[min(s.bit_count(),7-s.bit_count())-1]
 for l in (P.parents[1]/'astra_clifton4/real_orbits6.tsv').read_text().splitlines():
  d,*a,m0=map(int,l.split());c.add((d,tuple(sorted(a+[2*d-sum(a)]))))
 assert len(c)==243;D=collections.defaultdict(set);real={}
 for d,a in sorted(c):
  U=mask(a,d,6)
  if sum(ww(s)for s in range(1,64)if U>>s&1)<37:continue
  for t in set(itertools.permutations(a)):
   u=mask(t,d,6);h=u&((1<<32)-1);D[h].add(u>>32);real[u]=(d,t)
 assert len(real)==5362
 z={}; full={mask([1-i for i in b],1,5)for b in m.b};observed=set()
 for h in D:
  k=sum(w for s,w in W.items()if h>>s&1)
  assert k<=60
  if k==60:observed.add(h)
  if 43<=k<60:z[h]=k
 assert observed==full and len(observed)==126;assert collections.Counter(z.values())=={45:150,48:15}
 return D,z,real
def go(mark,hs,out):
 st=[p for p in m.gm if sorted(p[s]for s in mark)==sorted(mark)];labelled=hs;hs={trmask(h,p):w0 for h,w0 in labelled.items() for p in m.gm};assert all(sum(W[v]for v in W if h>>v&1)==w0 for h,w0 in hs.items());print('S6-saturated native special masks from all possible contracted labels',collections.Counter(hs.values()),flush=True);rawset=set(hs);outrows=collections.Counter();res=set();prefix=0
 while rawset:
  h=min(rawset);ss=[p for p in st if trmask(h,p)==h];orb={trmask(h,p)for p in st};assert orb<=rawset;rawset-=orb
  B=hs[h]-43; vals=[v for v in W if v not in mark];seen=set();rng=[]
  if B==2:rng=[(v,)for v in vals if W[v]==2]
  elif B==5:rng=[tuple(sorted((v,u)))for v in vals if W[v]==2 for u in vals if W[u]==3]
  else:raise Exception(B)
  prefix+=1
  for q in rng:
   if q in seen:continue
   seen.update(tuple(sorted(p[v]for v in q))for p in ss);tt=np.full(32,11,int);tt[0]=0
   for s in mark:tt[s]-=1
   for s in q:tt[s]+=1
   for s in range(1,32):tt[s]-=(h>>s)&1
   outrows['target']+=1
   for co in g['cohorts'](tt,11,24,outrows):
    key=h,tuple(sorted(co))
    if key in res:continue
    res.add(key);bs=[tuple(int(i)for i in m.b[j])for j in co];assert len(bs)==24
    assert all((sum(sum((1-b[i])*(s>>i&1)for i in range(5))==1 for b in bs)+(h>>s&1))==(0 if not s else 11-mark.count(s)+q.count(s))for s in range(32))
    print(json.dumps([h,bs]),file=out,flush=True)
 print(mark,'exceptional restrictions incl rank-deficient native projections',len(hs),'decorated special orbits',prefix,'native 25 bases',len(res),'stats',dict(outrows),flush=True)
if __name__=='__main__':
 D,hs,R=prepare();print('true 6D complete',len(R),'5D exceptional',collections.Counter(hs.values()),flush=True)
 for mk in [(1,1),(1,2)]:
  with (P/('5special-'+''.join(map(str,mk))+'.jsonl')).open('w')as o:go(mk,hs,o)

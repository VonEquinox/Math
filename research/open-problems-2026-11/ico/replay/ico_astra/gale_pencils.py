"""Pure coplanarity consequences of near-saturated uniform Gale types, also valid for generic perturbation surrogates when applicable."""
from gale_types import *
from functools import lru_cache
def readplanes(n):
 xy={ij:[] for ij in combinations(range(n),2)}
 for q in Path('/tmp/ico_grid'+('polar'if n==32 else'')+'.dat').read_text().splitlines()[1:]:
  a=tuple(map(int,q.split()))
  for ij in combinations(a,2):xy[ij].append(tuple(v for v in a if v not in ij))
 out={}
 for ij,eds in xy.items():
  todo=set(range(n))-set(ij);adj={k:set()for k in todo}
  for u,v in eds:adj[u].add(v);adj[v].add(u)
  parts=[]
  while todo:
   a=todo.pop();t=adj[a]|{a};assert all(adj[u]|{u}==t for u in t);todo-=t;parts.append(len(t))
  out[ij]=tuple(sorted(parts,reverse=True))
 return out
@lru_cache(None)
def fit(source,bins):
 if not source or source[0]==1:return sum(source)<=sum(bins)
 x,*rest=source
 for k,h in enumerate(bins):
  if h<x:break
  if k and bins[k-1]==h:continue
  b=tuple(sorted((*bins[:k],h-x,*bins[k+1:]),reverse=True))
  if fit(tuple(rest),b):return True
 return False
def pencils(C,i,j):
 n=len(C);a=C[i]|C[j];by={}
 for k,c in enumerate(C):
  if k in(i,j):continue
  K=a|c
  if K.bit_count()<=5:by[K]=by.get(K,0)+1
 s=list(by.values());s.extend([1]*(n-2-sum(s)));return tuple(sorted(s,reverse=True))
def test(n):
 geo=readplanes(n);pp=Counter(geo.values());print('target',n,'pencil profiles',len(pp),sorted(pp.items(),key=lambda x:-x[1])[:2],flush=True)
 for s,C0 in sorted(ordertypes().items(),key=lambda x:len(x[1])):
  d=len(C0)-n
  if not 0<=d<=3:continue
  C0=[sum(1<<v for v in c)for c in C0];levels=Counter();fails=0;hist=Counter()
  for exc in combinations(range(len(C0)),d):
   C=[c for k,c in enumerate(C0)if k not in exc];se=[set()for h in C];types=Counter()
   for i,j in combinations(range(n),2):
    if (C[i]|C[j]).bit_count()>4:continue
    h=pencils(C,i,j);ok=[q for q in pp if fit(h,q)];N=sum(pp[p]for p in ok);types[N]+=1;se[i].add(N);se[j].add(N)
   l=min(types);levels[l]+=1;fails+=l==0
   for a,b in types.items():hist[a]+=b
  print(n,'diag',s,'circuits',len(C0),'failed,all,min-profile-compat',fails,sum(levels.values()),dict(levels),flush=True)
if __name__=='__main__':test(int(sys.argv[1]))

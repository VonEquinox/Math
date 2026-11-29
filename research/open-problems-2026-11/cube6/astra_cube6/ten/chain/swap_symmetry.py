import os as operating
import sys,itertools,concurrent.futures,subprocess,math
from fractions import Fraction
from collections import Counter
from pathlib import Path
import numpy as np
sw=int(sys.argv[1]);dim=2;cap=int(sys.argv[2]);jobs=int(sys.argv[3]);tag=int(sys.argv[4])if len(sys.argv)>4 else 0;oo=7-2*sw
E=list(itertools.combinations(range(7),2));V=[v for v in range(1,128) if v.bit_count()<=3]
act=lambda g,p:sum(1<<E.index(tuple(sorted((p[a],p[b]))))for j,(a,b)in enumerate(E)if g>>j&1)
rho=tuple(list(range(oo))+[oo+((i-oo)^1) for i in range(oo,7)])
N=[p for p in itertools.permutations(range(7))if all(p[rho[k]]==rho[p[k]]for k in range(7))]
# Full S_dim normalizes the cyclic subgroup only in degrees 2,3. For prime 5 use the dedicated script.
assert dim in(2,3)
fixed=[];big=[];seen=set()
for s in range(21):
 if s in seen:continue
 o=[s];r=s
 while True:
  i,j=E[r];r=E.index(tuple(sorted((rho[i],rho[j]))))
  if r==s:break
  o.append(r)
 seen.update(o);(fixed if len(o)==1 else big).append(sum(1<<i for i in o))
assert all(x.bit_count()==dim for x in big)
from symmetry_geometry import rawrows
qq=rawrows();body="".join(" ".join(map(str,row))+"\n"for row in qq);aid={tuple(a[2:9]):i for i,a in enumerate(qq)};ai=[aid[tuple(r[2+i]for i in rho)]for r in qq]
seen=set();atomorbits=[]
for j in range(len(ai)):
 if j in seen:continue
 q=[j];nn=ai[j]
 while nn!=j:q.append(nn);nn=ai[nn]
 seen.update(q);atomorbits.append(q)
def gv(m):return np.array([max(0,10-sum(((v>>a)^(v>>b))&1 for j,(a,b)in enumerate(E)if m>>j&1))for v in V])
def ord_for(d):
 sc={}
 def score(f):
  if f not in sc:
   groups={}
   for v,z in zip(V,d):groups.setdefault((v.bit_count(),v&f),[]).append(int(z))
   sc[f]=sum(Fraction(sum(q)**2,len(q))for q in groups.values())
  return sc[f]
 return max((o+tuple(range(oo,7))for o in itertools.permutations(range(oo))),key=lambda o:tuple(score(sum(1<<j for j in o[:k]))for k in range(1,oo+1)))
def run(m,d,claim,forced=None):
 p=m.bit_count();o=ord_for(d);data=" ".join(map(str,[m,p,25-p,1946,*o]))+"\n"+" ".join(map(str,d))+"\n"+body
 t=subprocess.run([operating.environ.get("CUBESYM_EXE",str(Path(__file__).resolve().parent/"swgroup")),"/dev/stdin","6",str(cap),"-",str(sw)],input=data,text=True,capture_output=True,check=True);tail=next(q for q in t.stdout.splitlines()if q.startswith("base "));pos="WITNESS"in t.stdout
 if pos:
  ids=list(map(int,t.stdout.split("WITNESS")[-1].split()));assert len(ids)==25-p and Counter(ids)==Counter(ai[i]for i in ids)
  assert all(sum(qq[j][-1]>>i&1 for j in ids)>=z for i,z in enumerate(d));assert sum(qq[j][1]!=60 for j in ids)<=1
 if forced is not None:assert pos
 print(claim,sw,p,m,"".join(map(str,o)),"positive"if pos else"empty"if "cap-open 0 buckets 0" in tail else"open",tail,flush=True)
 return 1 if pos else 0 if "cap-open 0 buckets 0"in tail else -1
rs=[];stats=[]
for p in (10,11):
 ds=set()
 for k in range(len(big)+1):
  z=p-k*dim
  if not 0<=z<=len(fixed):continue
  for a in itertools.combinations(big,k):
   for b in itertools.combinations(fixed,z):m=sum(a)+sum(b);assert act(m,rho)==m;ds.add(m)
 n=len(ds)
 os=[]
 while ds:
  m=min(ds);o=set(act(m,p)for p in N);assert o<=ds;ds-=o;os.append(m)
 stats.append((p,n,len(os)));rs+=os
print("INVARIANT GRAPH CENSUS",sw,stats,flush=True)
for off,m in enumerate(rs[:2]):
 h=25-m.bit_count();U=[q for q in atomorbits if len(q)==dim and qq[q[0]][1]==60];F=[q for q in atomorbits if len(q)==1 and qq[q[0]][1]==60];rng=np.random.default_rng(554+off+dim);chosen=[];rem=h%dim
 for i in rng.choice(len(U),size=(h-rem)//dim,replace=False):chosen+=U[i]
 for i in rng.choice(len(F),size=rem,replace=False):chosen+=F[i]
 D=[sum(qq[j][-1]>>i&1 for j in chosen)for i in range(63)]
 run(m,D,"planted",True)
if tag==-1:exit()
if tag>1:rs=rs[:tag]
with concurrent.futures.ThreadPoolExecutor(jobs)as ex:res=list(ex.map(lambda m:run(m,gv(m),"case"),rs))
print("RESULT",sw,Counter(res),stats,flush=True)


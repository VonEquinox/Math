"""Local ternary repairs of the fractional binary 8D fundamental-period cover.
No lower bound is inferred by filtering orbit columns. All successes written only after a native integer check."""
from star_period_search import variants,comp
from star_cover_witness import zeta
from math import comb
from collections import defaultdict,Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement
from pathlib import Path
import numpy as np,json,sys
def make(mode,star=False):
 n=8;N=256;L=840;t=np.array([s.bit_count()for s in range(N)],dtype=np.int64);pts=np.array([[s>>j&1 for j in range(8)]for s in range(N)],dtype=np.int16)
 key=variants(n,mode);G=defaultdict(list)
 for b in comp(9,7):
  c=tuple(1-x for x in b)
  if star and sum(x<0 for x in c[:-1])>1:continue
  G[key(c)].append(c)
 groups=list(G.values());C=np.array([np.count_nonzero(pts@np.array(v,dtype=np.int16)[:,:n].T==1,axis=1)for v in groups]).T
 D=zeta(C,-1);sg=np.array([0]+[((-1)**(s-1))*L//s for s in t[1:]],dtype=np.int64);D=D*sg[:,None]
 for j in range(n):
  i=1<<j;V=D.reshape(-1,2*i,D.shape[1]);V[:,:i]-=V[:,i:]
 # Every ordinary binary column orbit forms in coefficient space exactly an orbit indicator; fixes hidden reference.
 drows=np.array([3*280*L//(int(s)*comb(n,int(s)))for s in t[1:]],dtype=np.int64);A=D[1:].T
 assert np.all(drows%L==0);need=drows//L
 # distinct native matrix constraints.
 _,rr=np.unique(A.T,axis=0,return_index=True);rr=sorted(rr);A=A[:,rr];need=need[rr]
 ids=np.array([j for j,v in enumerate(groups)if not all(all(x in (0,1)for x in c[:8])for c in v) and len(v)<=761],dtype=np.int32)
 mat=A[ids]
 goods=[(tuple(map(int,3*v//L)),[int(j)])for j,v in zip(ids,mat)if np.all(3*v%L==0)]
 # Pairs whose non3 residues cancel, retain those realistic at low cost.
 classes=defaultdict(list)
 for j,x in enumerate(mat):classes[(3*x%L).tobytes()].append(j)
 for z,sub in classes.items():
  if not np.any(np.frombuffer(z,dtype=np.int64)):continue
  other=classes.get(((-np.frombuffer(z,dtype=np.int64))%L).tobytes(),[])
  for i in sub:
   for j in other:
    if j<i or len(groups[ids[i]])+len(groups[ids[j]])>300:continue
    v=3*(mat[i]+mat[j])//L;goods.append((tuple(map(int,v)),[int(ids[i]),int(ids[j])]))
 # Remove only exact duplicate coefficient vectors (not costs).
 seen={}
 for v,src in goods:
  if not any(x%3 for x in v):continue
  if v not in seen:seen[v]=src
 goods=list(seen.items());print(mode,'rows',len(rr),'groups',len(groups),'distinct ternary repairs',len(goods),flush=True)
 return groups,C,D[1:],rr,need,goods
def seek(mode):
 from scipy.optimize import milp,Bounds,LinearConstraint
 G,C,D,rr,need,goods=make(mode)
 if not goods:return
 g=np.array([x for x,_ in goods],dtype=np.int32);cost=np.array([sum(len(G[j])for j in js)for _,js in goods]);lens=len(need)
 def check(u,label):
  v=dict();u=np.asarray(u)
  for i in np.flatnonzero(u):
   for o in goods[i][1]:v[o]=v.get(o,0)+int(u[i])
  real=3*280*840//(np.array([s.bit_count()*comb(8,s.bit_count())for s in range(1,256)],dtype=np.int64))
  rem=real.copy()
  for j,a in v.items():rem-=3*a*D[:,j]
  if np.any(rem%2520)or np.any(rem<0):return False
  b=rem//2520;planes=Counter()
  for j,a in v.items():
   for c in G[j]:planes[c[:8]]+=a
  for s,mu in enumerate(b,1):
   if mu:planes[tuple(s>>j&1 for j in range(8))]+=int(mu)
  vs=[sum(mu for c,mu in planes.items() if sum(x for j,x in enumerate(c)if s>>j&1)==1)for s in range(256)]
  assert vs==[0]+[280]*255 and sum(planes.values())==761
  out=dict(n=8,k=280,size=761,uniform=True,group=mode,method=label,planes=[dict(normal=list(x),multiplicity=int(mu))for x,mu in planes.items()])
  (Path(__file__).parent/'certificate_examples/first_period_n8_k280.json').write_text(json.dumps(out,separators=(',',':'))+'\n');print('EXACT 8D PERIOD',mode,label,len(planes),flush=True);return True
 # Enumerate all selections of up to four repair bundles via two-sums on the ternary syndrome.
 nz=len(goods);order=np.argsort(cost);small=order[cost[order]<=240][:650]
 key=lambda v:np.asarray(v%3,dtype=np.int8).tobytes()
 E=defaultdict(list);E[key(np.zeros(lens,dtype=int))].append(())
 for i in small:E[key(g[i])].append((i,))
 for a,i in enumerate(small):
  for j in small[a:]:
   if cost[i]+cost[j]<=500:E[key(g[i]+g[j])].append((i,j))
 tests=0
 for k,ps in E.items():
  other=E.get(key(need-np.frombuffer(k,dtype=np.int8)),[])
  for a in ps:
   for b in other:
    ix=a+b
    if sum(cost[i]for i in ix)>761:continue
    tests+=1;v=need-g[list(ix)].sum(axis=0) if ix else need
    if min(v)>=0:
     u=np.zeros(nz,dtype=int)
     for i in ix:u[i]+=1
     if check(u,'four ternary bundles'):return True
    if tests>=1500000:break
   if tests>=1500000:break
  if tests>=1500000:break
 print('syndrome pair tests',tests,flush=True)
 # Threshold-only linear constraints in binary-coefficient space; every small returned row is independently expanded.
 A=np.column_stack([g.T,3*np.eye(lens,dtype=np.int32)])
 obj=np.r_[cost,np.zeros(lens)];ub=np.r_[761//cost,np.full(lens,761)]
 res=milp(obj,integrality=np.ones(nz+lens),constraints=LinearConstraint(A.astype(float),need,need),bounds=Bounds(0,ub),options={'time_limit':15,'threads':1})
 print('restricted ternary MILP',res.status,res.x is not None,flush=True)
 if res.x is not None:return check(np.rint(res.x[:nz]).astype(int),'ternary constructive integer program')
 return False
if __name__=='__main__':
 for s in sys.argv[1:]or ['pairs4D','pairs4C','D4D4','dihe8','cycle8','pairs4P']:
  if seek(s):break

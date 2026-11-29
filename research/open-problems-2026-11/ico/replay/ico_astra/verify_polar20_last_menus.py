"""Independently construct a strict enough true-facet menu for EVERY stopped native segment, including X_j in the four true spanning vertices. Compute each corner's actual normal by four-vector cofactors, not 5-ray determinant/sign cache, and verify each resulting formula implies an option in the original relaxed UNSAT instance."""
from polar_b20_moving_facets import raw,inf,h
from functools import lru_cache
from itertools import combinations,permutations,product
from collections import Counter
import json,sys
Z=(0,0)
def a(x,y):return x[0]+y[0],x[1]+y[1]
def neg(x):return -x[0],-x[1]
def m(x,y):return x[0]*y[0]+x[1]*y[1],x[0]*y[1]+x[1]*y[0]+x[1]*y[1]
def sign(v):
 a,b=v;q=2*a+b
 if not b:return (a>0)-(a<0)
 if not q or (q>0)==(b>0):return (b>0)-(b<0)
 det=q*q-5*b*b;assert det;return((q>0)-(q<0))*((det>0)-(det<0))
def run(k,r):
 V,I=raw(k,r);G,edges,*_=inf(k);kept=[v[0]for v in I if len(v)==1];miss=sorted({v[-1]for v in I if len(v)>1});P=20+(20-len(kept));X=I+[(v[0],)for v in I if len(v)>1]+[(u,)for u in miss];physical={m:{kept.index(next(v for v in e if v!=m))for e in edges if m in e}for m in miss}
 @lru_cache(None)
 def minor(ids,cs):
  if not ids:return (1,0)
  val=Z
  for j,w in enumerate(cs):
   v=m(V[ids[0]][w],minor(ids[1:],cs[:j]+cs[j+1:]));val=a(val,v if j%2==0 else neg(v))
  return val
 @lru_cache(None)
 def norm(ids):
  cols=(0,1,2,3,4);return tuple(minor(ids,cols[:i]+cols[i+1:])if i%2==0 else neg(minor(ids,cols[:i]+cols[i+1:]))for i in cols)
 @lru_cache(None)
 def dot(n,v):
  z=Z
  for x,y in zip(n,V[v]):z=a(z,m(x,y))
  return sign(z)
 def seq(c):
  ns=[norm(t)for t in product(*(I[j]for j in c))];A=[]
  for j,xx in enumerate(X):
   if j in c:A.append((0,0,0));continue
   s=[dot(n,v)for n in ns for v in xx];A.append((min(s),max(s),s[0]))
  return A
 stored=json.loads((h/f'polar_b20_eachsep_{k}_{r}.json').read_text())['menus'];K={i:set()for i in range(len(kept),20)}
 for c in combinations(range(20),4):
  J=[i for i in c if i>=len(kept)]
  if not J:continue
  tt=seq(c)
  for sg in (1,-1):
   A=tt if sg>0 else [(-mx,-mn,-bas)for mn,mx,bas in tt];Q=A[:P]
   if any(mx<0 or mx==0 and bas<0 for mn,mx,bas in Q):continue # base coefficient has positive Bernstein mass in the full half-open box
   z=sum(1<<j for j,(mn,mx,bas)in enumerate(Q)if mx<=0);p=sum(1<<j for j,(mn,mx,bas)in enumerate(Q)if mn>=0 and bas>0)
   for i in J:
    m0=I[i][-1];u=miss.index(m0)
    if A[P+u][0]>=0:continue
    po=p|sum(1<<v for v in physical[m0])
    if z&po:continue
    assert z>>i&1;K[i].add((z,po))
 out={};counts=[]
 for i,opts in K.items():
  opts=sorted(opts,key=lambda x:(x[0].bit_count()+x[1].bit_count(),x));L=[]
  for z,p in opts:
   if not any(not(zz&~z or pos&~p)for zz,pos in L):L.append((z,p))
  assert L
  for z,p in L:assert any(not(zz&~z or pp&~p)for zz,pp,_,_ in stored[str(i)]),(k,r,i,z,p)
  out[i]=[(z,p,[],0)for z,p in L];counts.append((i,len(L),len(stored[str(i)])))
 (h/f'polar_b20_eachsep_inverse_{k}_{r}.json').write_text(json.dumps(dict(k=k,r=r,a=len(kept),physical=P,menus=out),separators=(',',':'))+'\n');print('PASS independent oriented 4-normal cofactors, every real containing facet and every guarded latent segment. Strict native geometric menus each imply a literal original certified weak option.',k,r,counts,flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:3]))

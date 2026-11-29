"""Exact raw-cut containment and normalized wedge tests for the seven-dimensional covering problem.
No floating point used. A normalized candidate row can be any genuine maximal real trace or a canonical wedge.
"""
from fractions import Fraction
from functools import lru_cache
from collections import Counter
from itertools import combinations
from seven19_seed_price_replay import E,CUT,cube,oracle
from seven19_grid_twofold_checker import wedges
from seven19_trigger_sources import gen
from seven19_expand_twofold import extreme
W=frozenset(wedges())
@lru_cache(None)
def weights(n=7):
 from math import comb
 return tuple(0 if not s else Fraction(1,s.bit_count()*comb(n,s.bit_count()))for s in range(1<<n))
@lru_cache(None)
def lubell(h,n=7):
 return sum((q for j,q in enumerate(weights(n))if h>>j&1),Fraction(0))
def slots(B,S):
 """Among G plus canonical physically fixed noncuts S, nonunit-weight deficits cannot exceed 17/20."""
 # Applicable only after normalizing the ENTIRE cover; here B itself has explicitly fixed original cut sheets.
 # For branch candidates the underlying maximal or wedge traces are exactly specified, so their weights are fixed.
 work=list(B)+list(S);gap=Fraction(17,20)-sum((1-lubell(h) for h in S),Fraction(0))
 if gap<0:return None,('weighted physical sheets already exceed global total defect',str(gap))
 one=sum(s in W for s in S);assert one<=1
 if not one:return gap,None
 return gap,'remove all future canonical wedges'
def extra_wedge(S):
 return {cube^h for h in W}if any(h in W for h in S)else set()
def cleanhead(H):
 return all(h in W or extreme(h) for h in H) and sum(h in W for h in H)<=1
def raw_contains(h):
 return tuple(e for e in E if h!=CUT[e] and (h&~CUT[e])==0)
def target_bounds(G,S):
 B=[CUT[e]for e in G]; _,R=gen(G);F=oracle(B+list(S),G);cap=[max(0,8-len(G)-sum(h in R and R[h][0][j]>=0 for h in S))for j in range(len(G))]
 V=[(h,v)for h,(v,a)in R.items() if h not in S and cleanhead([h]) and all(h&f for f in F)]
 need=sum(cap)
 double=Counter()
 for h,v in V:
  mark=[j for j,x in enumerate(v)if x>=0 and cap[j]>0];assert len(mark)<=2
  if len(mark)==2:double[tuple(mark)]+=1
 D=list(sorted(double.items()));cc=tuple(cap)
 @lru_cache(None)
 def bmatch(k,r):
  if k==len(D):return 0
  ((u,v),m)=D[k];out=bmatch(k+1,r)
  for z in range(1,1+min(m,r[u],r[v])):
   p=list(r);p[u]-=z;p[v]-=z;out=max(out,z+bmatch(k+1,tuple(p)))
  return out
 M=bmatch(0,cc);return (need-M,len(V),cap,dict(double))
def analytic_double(G):
 from collections import deque
 n=8;L=[{v for u,v in G if u==i}|{u for u,v in G if v==i}for i in range(n)];D=[]
 for u in range(n):
  a=[100]*n;a[u]=0;q=deque([u])
  while q:
   v=q.popleft()
   for w in L[v]:
    if a[w]==100:a[w]=a[v]+1;q.append(w)
  D.append(a)
 out=set()
 for z in range(8):
  for a,b in combinations(sorted(L[z]),2):
   for c in range(8):
    if D[a][c]<3 or D[b][c]<3:continue
    v=[0]*8;v[z]=-1
    for j in (a,b,c):v[j]=1
    h=sum(1<<s for s in range(1,128)if sum(v[j]for j in range(7)if s>>j&1)==1)
    out.add(h)
 return out
def audit(atl):
 from pathlib import Path
 from itertools import product
 p=Path(atl)
 assert {lubell(h)for h in W}=={Fraction(1,2)}
 # All pure raw equality examples can be recognized and realized by five-fold normalized coefficients.
 fixed=0
 for x,y in E:
  q=CUT[x,y]
  for u,v in combinations([j for j in range(8)if j not in (x,y)],2):
   h=q&~CUT[u,v];H=[0]*8;H[x]=H[y]=5;H[u]=2;H[v]=-2
   q2=sum(1<<s for s in range(1,128)if sum(H[i]for i in range(7)if s>>i&1)==5)
   assert q2==h and lubell(h)==Fraction(2,3) and (x,y)in raw_contains(h);fixed+=1
 assert fixed==420
 result=[]
 for line in p.read_text().splitlines():
  g,p,num=map(int,line.split())
  if not(6<=p<=8):continue
  G=[e for j,e in enumerate(E)if g>>j&1];r=gen(G)[1]
  real={h for h,(v,a)in r.items()if sum(x>=0 for x in v)==2}
  dist=analytic_double(G);assert dist==real,(g,len(real),len(dist));b=target_bounds(G,[])
  result.append((g,p,len(dist),b[0]))
  print('GRAPH',g,p,len(dist),'minimum necessary active normalized rows at least',b[0])
 print('Portable exact checks: 420 oriented-cut/equality cases, 168 wedge weights,',len(result),'two-response graph-distance identities.')
if __name__=='__main__':
 import sys;audit(sys.argv[1])

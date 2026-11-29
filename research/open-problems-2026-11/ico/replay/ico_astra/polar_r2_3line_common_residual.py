"""Necessary common global-height subspace for a two-twin rank-two model (three real L slots). The two nonparallel transverse directions span the actual quotient mod L. Their twin heights are balanced off D_1, resp. D_2. Every actual source height therefore belongs to H_{D1}+H_{D2}, never just the much larger H_K. This file enumerates exact physical ray/support menus for the global common space, before optional genuine within-virtual support constraints. Does not identify an exact unrestricted lower bound by itself."""
from polar_r2_three_line_four import *
from polar_rankone_four_line_cones import dd as joints,one,sumq
from collections import defaultdict
from polar_ranktwo_fourline_outside import Jallowed
from fractions import Fraction
@lru_cache(None)
def null(D):
 keep={a for j in Bc if j not in D for a in Bc[j]};return ker([z for i,z in enumerate(Bal)if i in keep])
@lru_cache(None)
def space(K,C):
 D=[tuple(j for j in K if not(b>>j&1))for b in C];z=null(D[0])+null(D[1]);p,M=ref(z);return tuple(tuple(v)for v in M[:len(p)])
def lists(K):
 x=next(x for x in json.loads((h/'polar_r2_3line_cores4.json').read_text())if tuple(x[0])==K);fam={form(K,p)for p,m in x[3]};c=Counter()
 for pr,V in fam:c[V]+=1
 G0={};tags={}
 for v in c:
  H=space(K,v)
  if H not in G0:G0[H]=len(G0)
  tags[v]=G0[H]
 return G0,tags
def faces(rs):
 N=len(rs);M=[sum(1<<k for k,m in enumerate(rs)if m>>i&1)for i in range(30)];F=(1<<N)-1;g0=[sum(1<<i for i in range(30)if S[i][j]==O)for j in range(32)];dc=[F^reduce(or_,(M[i]for i in bits(z)),0)for z in g0];todo=[F];done={F};out=set()
 while todo:
  a=todo.pop()
  for c0 in dc:
   b=a&c0
   if b and b not in done:
    done.add(b);todo.append(b);r=sum(1<<u for u,m in enumerate(M)if b&m);c=raysupport(r);out.add((r,c))
 return sorted(out)
from functools import reduce
from operator import or_
def build(K):
 G0,tags=lists(K);counts=Counter();fn=h/('polar_r2_common_'+'_'.join(map(str,K))+'.json');y0={v:k for k,v in G0.items()};out=[]
 for idx,H in sorted(y0.items()):
  d=len(H);B=list(zip(*H));I=set(map(tuple,B));R=joints(I,d);rs=[]
  for z in R:
   r=0
   for i,row in enumerate(B):
    x=sumq(mul(a,b)for a,b in zip(z,row)if a!=O and b!=O);assert sign(x)>=0
    if x!=O:r|=1<<i
   assert r;rs.append(r)
  assert len(set(rs))==len(rs);Y=faces(rs);out.append([d,rs,Y]);counts[d]+=1
  print('physical K',K,'common-space ID',idx,'dimension',d,'positive extremal rays',len(rs),'nonempty candidate Γ rectangles',len(Y),flush=True)
 fn.write_text(json.dumps({'K':K,'tag':sorted([list(v),i]for v,i in tags.items()),'X':out},separators=(',',':'))+'\n');print('PASS',K,'distinct common global source-height spaces by dimension',dict(counts),flush=True)
if __name__=='__main__':
 sh,mod=map(int,sys.argv[1:3])
 for i,(K,n)in enumerate(reps(4)):
  if i%mod==sh:build(K)

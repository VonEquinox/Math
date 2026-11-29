"""All maximizations of each folded 6D optimum must land in the verified 103-graph envelope. Positive and negative intersection demands are collective capacities, not 'different optima must be identical'."""
from pathlib import Path
from itertools import combinations,permutations
from functools import cache
import numpy as np,os
P=Path(__file__).parent;F=list(combinations(range(7),2));E=list(combinations(range(8),2))
@cache
def small():
 fp=P.parent/'astra_cube6/robust11/three_patterns/small_pair_table/lift7_support/seven18_source_graphs.tsv';S=[int(l.split()[1])for l in fp.read_text().splitlines()];orig=np.array([[s>>j&1 for j in range(21)] for s in S],dtype=np.int32);perm=np.array([[1<<F.index(tuple(sorted((p[i],p[j]))))for i,j in F]for p in permutations(range(7))]);return np.unique((orig@perm.T).ravel())
def transfer(g):
 ed=[E[i]for i in range(28)if g>>i&1];L=[];G=None if os.environ.get('SEVEN_TRIANGLE_ONLY') else small()
 for e in ed:
  i,j=e;other=[u for u in range(8)if u not in e];mapping=[(other.index(u)if u in other else 6)for u in range(8)];new=[tuple(sorted((mapping[a],mapping[b])))for a,b in ed if (a,b)!=e]
  if len(set(new))<len(new):return []
  fixed=sum(1<<F.index(a)for a in new)
  if G is None:
   tri=[sum(1<<F.index(q)for q in combinations(z,2))for z in combinations(range(7),3)];
   if any(fixed&u==u for u in tri):return []
   poss=[0]
   for j in range(21):
    if fixed>>j&1:continue
    poss+= [a|1<<j for a in poss if not any((fixed|a|1<<j)&u==u for u in tri)]
   ok=np.array(sorted(poss),dtype=np.int32)
  else:ok=G[(G&fixed)==fixed]^fixed
  if not len(ok):return []
  L.append((e,other,int(fixed),ok))
 return L
if __name__=='__main__':
 import sys
 Z=[];C={};large=[]
 for l in Path(sys.argv[1]).read_text().splitlines():
  g,p,tr=map(int,l.split());V=transfer(g)
  if V:Z.append(l);C[p]=C.get(p,0)+1
  if p>=9:large.append((g,p,[len(z[-1])for z in V]))
 print('source labeled',len(small()),'survive',C,'top',large);Path(sys.argv[2]).write_text('\n'.join(Z)+'\n')
def graph_capacity(g,V,t):
 # V contains 7D augmented numerators incl denominator, n rows. Each S6 restriction Q_H is actual 63-hit vector written on the six unmerged labels.
 A=np.asarray(V,dtype=np.int32);n=len(A);discard=np.zeros(n,dtype=bool);R={};xs=np.array([[(s>>i)&1 for i in range(6)]for s in range(1,64)],dtype=np.int32);cutm=[sum(1<<s for s in range(1,64)if ((s>>i)^(s>>j))&1)for i,j in F]
 for (e,other,fix,targets)in transfer(g):
  H=xs@A[:,np.array(other)+1].T==A[:,0];raw=np.packbits(np.vstack([np.zeros((1,n),dtype=bool),H]),axis=0,bitorder='little').T.copy().view(np.uint64).ravel();discard|=raw==0;C=np.zeros(n,dtype=np.int32)
  for i,b in enumerate(cutm):C|=(((raw&~np.uint64(b))==0).astype(np.int32)<<i)
  union=int(np.bitwise_or.reduce(targets));discard|=(C&~union)!=0
  I=[i for i in range(21)if union>>i&1]
  if len(I)<=11:qs={sum(1<<i for i in s)for q in range(1,len(I)+1)for s in combinations(I,q)}
  else:qs={sum(1<<i for i in s)^c for q in range(0,4)for s in combinations(I,q)for c in(0,union)}-{0}
  tt=targets.tolist()
  for Q in sorted(qs):
   ub=max((m&Q).bit_count()for m in tt)
   if ub>=t:continue
   v=(C&Q)!=0
   if not np.any(v):continue
   key=np.packbits(v,bitorder='little').tobytes();R[key]=min(R.get(key,t),ub)
 return discard,[np.unpackbits(np.frombuffer(v,dtype=np.uint8),bitorder='little')[:n].astype(bool)for v in R],list(R.values())

def forbidden_fold(g):
 ed={E[j]for j in range(28)if g>>j&1};Z=set()
 for a,b in ed:
  others=[h for h in range(8)if h not in(a,b)];fmap={h:j for j,h in enumerate(others)};fmap[a]=fmap[b]=6;anchors=others+[a];base={tuple(sorted((fmap[i],fmap[j])))for i,j in ed if (i,j)!=(a,b)}
  for h,l in F:
   # Already an edge or closing a triangle: it cannot be a possible (six-dimensional) cut enlargement of another sheet.
   if (h,l)not in base and not any(tuple(sorted((h,u)))in base and tuple(sorted((l,u)))in base for u in range(7)if u not in(h,l)):continue
   c,d=anchors[h],anchors[l];Z.add(sum(1<<s for s in range(1,128)if ((s>>a^s>>b)&1)==0 and ((s>>c^s>>d)&1)==0))
 return sorted(Z)

"""Individual, including nonmaximal, five-dimensional triangular quotas under each actual double-fold. A six-dimensional true graph is simple and triangle-free with at least seven edges, hence contracting its surviving edge leaves at least six DISTINCT real 5D edges. Forbidden exact six-supports remain forbidden whatever their multiplicity. On each further contraction, at most 17-f(d,7) internal actual cuts can vanish. No symmetry of the whole 7D cover."""
from itertools import permutations,combinations
from functools import cache
import numpy as np
def trans(x,p):return sum(1<<p[j]for j in range(8)if x>>j&1)
@cache
def bad6():
 from five17_six_support_replay import EX
 fs=list(combinations(range(6),2));B=set()
 for m in EX:
  es=[fs[i]for i in range(15)if m>>i&1]
  for p in permutations(range(6)):B.add(sum(1<<fs.index(tuple(sorted((p[i],p[j]))))for i,j in es))
 return B
class DoubleFeatures:
 def __init__(self,G,aut):
  from seven19_pair_template_graphs import blocks
  # Note: degree caps here use raw five-cuts only. Every legitimate projection can be folded further whether or not its remaining planes are maximal.
  B=bad6();f5=list(combinations(range(6),2));part=[];gg=[]
  def allpart(s):
   if not s:yield [];return
   i=s[0]
   for p in allpart(s[1:]):
    yield [[i]]+p
    for j in range(len(p)):yield [*p[:j],[i]+p[j],*p[j+1:]]
  for b in allpart(list(range(6))):
   d=len(b)-1
   if d not in(1,2,3,4):continue
   m=sum(1<<i for i,(u,v)in enumerate(f5)if any(u in s and v in s for s in b));part.append((m,17-{1:7,2:11,3:13,4:15}[d]))
  self.blks=[];D={};orbs={};records=[]
  def key(P,S,sg):
   # Every element of S is an UNordered pair of disjoint blocks represented by their bit masks; source P distinguishes sequentially labelled folds even if the partition is the same.
   h=(P,S,sg)
   if h not in orbs:
    o={(tuple(sorted(tuple(sorted((p[i],p[j])))for i,j in P)), tuple(sorted(tuple(sorted((trans(i,p),trans(j,p))))for i,j in S)),sg)for p in aut}
    v=min(o);orbs.update({a:v for a in o})
   return orbs[h]
  for pair in combinations(G,2):
   b=blocks(G,pair);ms=[sum(1<<q for q in s)for s in b];ed=[tuple(sorted((ms[i],ms[j])))for i,j in f5];q=[next(i for i,s in enumerate(b)if v in s)for v in range(8)];m0=sum(1<<f5.index(tuple(sorted((q[v],q[w]))))for v,w in G if(v,w)not in pair);assert m0.bit_count()==len(G)-2
   vals=[]
   def add(m,sg,need):
    h=key(pair,tuple(sorted(ed[j]for j in range(15)if m>>j&1)),sg);idx=D.setdefault(h,[len(D),0,0]);idx[1]+=need;idx[2]+=1;vals.append((idx[0],m,sg))
   # All listed F contain the fixed three (or more) projected original cut edges. For higher p empty range gracefully.
   for k in range(m0.bit_count(),7):
    for more in combinations([l for l in range(15)if not m0>>l&1],k-m0.bit_count()):
     F=m0+sum(1<<l for l in more);r=max(0,6-k)
     if k==6 and F in B:r=1
     if r:add(32767^F,1,r)
   for m,u in part:
    v=u-(m&m0).bit_count();assert v>=0
    add(m,-1,-v)
   self.blks.append(np.array([[k in s for s in b]for k in range(8)],dtype=np.int16));records.append(vals)
  lim=len(D);self.Dim=lim;rhs=np.zeros(lim,dtype=np.int32);N=rhs.copy();self.T=[]
  for ix,r,z in D.values():rhs[ix]=r;N[ix]=z
  self.scale=np.maximum(1,(N+99)//100);self.rhs=-((-rhs)//self.scale)
  for term in records:
   A=np.zeros((16,lim),dtype=np.int16)
   for k,m,sg in term:
    for j in range(15):
     if m>>j&1:A[1+j,k]+=sg
   self.T.append(A)
 def features(self,coef,d):
  E=list(combinations(range(6),2));out=np.zeros((len(coef),self.Dim),dtype=np.int16)
  for bm,L in zip(self.blks,self.T):
   a=coef@bm;good=((a==d).sum(axis=1)==2)&((a!=0).sum(axis=1)==2);j=np.zeros(len(coef),dtype=int)
   for k,(i,v)in enumerate(E):j[good&(a[:,i]==d)&(a[:,v]==d)]=1+k
   out+=L[j]
  return -((-out)//self.scale)

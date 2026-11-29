"""Independent last gate: build mandatory positive three-circuit hyperedges
by whole same-sign substitution families, not one labeled triple at a time.
Independent row reduction (SymPy integer-domain) and explicit raw source/row
constraints, not marker-image pretests on tentative individual slots."""
from t10_rank3_m7_raw import P,A,ALL,RALL
from sympy import Matrix
from sympy.polys.matrices import DomainMatrix
from itertools import product,combinations,permutations
from functools import lru_cache
from collections import Counter
import json
Q=json.loads((P/'t10_rank3_m7_raw_survivors.json').read_text())
@lru_cache(None)
def dim(R,J):
 a=[r for e,r in enumerate(A)if J>>e&1]
 C=[i for i in range(32)if R>>i&1]
 if not C or not a:return 0
 return DomainMatrix.from_Matrix(Matrix([[row[i]for i in C]for row in a])).rank()
def m(it):return sum(1<<v for v in set(it))
def poss(R,J):return dim(R,J)!=dim(R,ALL)
def orientcharts(k):
 if k==2:return ((2,),(1,1))
 assert k==3
 return ((3,),(2,1),(1,1,1))
stats=Counter()
for w,E,X,Y,b,J,z,Z in Q:
 ap,pp,F,pa=z
 T=[v for v in X if v!=b and v not in J];assert len(T)==3
 mask={v:RALL^Z[v]for v in X}
 F=[tuple(v for v in Y if T[k] in E[v]) for k in range(3)]
 M=ALL^m(Y)
 n=0;asgn=[];r=[];dp=[];inpair={}
 for h,g in enumerate(ap):
  B=[J[j]for j in g];n+=len(g)+1
  q=RALL
  for v in B:q&=mask[v];inpair[v]=h
  f=M|m(j for j in Y if set(E[j])&set(B))
  asgn.append(((len(r),),tuple(range(len(r)+1,len(r)+len(g)+1))))
  r.extend([q,*(mask[v]for v in B)]);dp.append(f)
 for sizes in orientcharts(10-n):
  axes=list(asgn);R=r+[RALL]*(10-n);d=dp+[M]*len(sizes)
  pos=n
  for size in sizes:axes.append((tuple(range(pos,pos+size)),));pos+=size
  o=[sum(map(len,g))for g in axes]
  if max(x+y for x,y in combinations(o,2))>5:continue
  lookup={i:j for j,g in enumerate(axes)for h in g for i in h}
  blocks=[]
  for abc in combinations(range(len(axes)),3):
   B=frozenset(abc)
   if sum(o[i]for i in B)>5:continue
   for L in product(*(axes[i]for i in abc)):
    f=tuple(map(tuple,product(*L)))
    if len(f)>3:continue
    bs=[]
    for j,tt in enumerate(f):
     allowed=[]
     for k,v in enumerate(T):
      p=next(i for i,g in enumerate(pp)if k in g)
      if sum(o[u]for u in B|set(pa[p]))>5:continue
      if all(poss(R[u]&mask[v],d[lookup[u]]|m(F[k]))for u in tt):allowed.append(k)
     bs.append(allowed)
    if any(not a for a in bs):continue
    for ks in product(*bs):
     if len(set(ks))!=len(ks):continue
     blocks.append((B,ks,f))
  full=(1<<3)-1
  def rec(j,s,us,occupied):
   if s==full:
    yield us
   else:
    for B,I,tt in blocks[j:]:
     x=m(I)
     if B in occupied or x&s:continue
     yield from rec(blocks.index((B,I,tt),j)+1,s|x,us+tuple(zip(I,tt)),occupied|{B})
  for TS0 in rec(0,0,(),set()):
   TS=dict(TS0)
   PL=[set(pa[p])|{lookup[i]for k in g for i in TS[k]}for p,g in enumerate(pp)]
   if max(sum(o[i]for i in P0)for P0 in PL)>5 or any(len(C&D)>1 for C,D in combinations(PL,2)):continue
   x=R[:];yy=[M]*len(axes)
   for k,t in TS.items():
    for i in t:x[i]&=mask[T[k]]
   for j in Y:
    jx={inpair[v]for v in E[j]if v in inpair}
    jt=[T.index(v)for v in E[j]if v in T]
    axes_j=set(jx)
    if jt:
     P0=next(PL[i]for i,g in enumerate(pp)if set(jt)<=set(g))
     axes_j|=P0
    else:
     for P0 in PL:
      if len(jx)==2 and jx<=P0:axes_j|=P0
    for a in axes_j:yy[a]|=1<<j
   stats[w,'literal actual checks']+=1
   for i in range(10):
    if not poss(x[i],yy[lookup[i]]):break
   else:raise AssertionError((w,E,X,Y,b,J,z,Z,TS))
print('PASS independent all-substitution circuit blocks and raw exact integer-domain rank',dict(stats),flush=True)

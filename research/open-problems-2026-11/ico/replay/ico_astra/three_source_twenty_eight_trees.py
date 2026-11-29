"""28/30 tangent targets, exceptional antipodal pair omitted. Enumerate all ways to assign compulsory native stars to three rows in every modular maximal cover. Prune only by full modular column rank. Dimension-one actual kernels (and any remaining lower-rank families separately) are checked over Q(phi)."""
from three_source_nearbalanced import *
from original_balanced_real import mul,sub,add,sumq,neg,div
from original16_exact_finish import P as V,sign
from functools import reduce,lru_cache
from itertools import permutations
def go():
 A,I,P=data();D=(0,1);R=basis(A,P,D);Z,ms,cc=probe(R,I,D);n=len(R[0]);assert n==8;dm=16;F251=modmat(R,251,118)
 def row(k,f):
  v=[O]*16;v[4*k:4*k+4]=R[f][:4];v[12:]=R[f][4:];return v
 def rows(M):
  return [row(k,f)for k,m in enumerate(M)for f in range(32)if m>>f&1]
 star=[sum(1<<f for f in ic)for ic in I]
 def moda(k,f):
  v=[0]*16;v[4*k:4*k+4]=F251[f][:4];v[12:]=F251[f][4:];return tuple(v)
 B0={};numeric=set();unknown={};counts=Counter()
 @lru_cache(None)
 def rank(M):
  Z0=rref([moda(k,f)for k,m in enumerate(M)for f in range(32)if m>>f&1],251,17);return len(Z0)
 @lru_cache(None)
 def exact(M):
  K=ker(rows(M));deltas=[sumq(mul(v[k+12],sumq(mul(A[0][f],R[f][4+k])for f in range(32)))for k in range(4))for v in K]
  if all(s==O for s in deltas):return ()
  return tuple(tuple(v)for v in K)
 def evaluate(v):
  X=[v[4*k:4*k+4]for k in range(3)];U=[[sumq(mul(a,b)for a,b in zip(r[:4],u))for u in X]for r in R];scores=[]
  for sense in [1,-1]:
   mask=[]
   for j,ic in enumerate(I):
    m=0
    for k in range(3):
     if all(sense*sign(sub(U[f][a],U[f][k]))>=0 for f in ic for a in range(3)):m|=1<<k
    mask.append(m)
   scores.append(sum(bool(m)for m in mask))
   if all(mask[j]for j in range(2,30)):
    w=tuple(t if sense==1 else neg(t)for t in v);z=next(t for t in w if t!=O);z=z if sign(z)>0 else neg(z);numeric.add(tuple(div(t,z)for t in w))
  counts['checked-real-ray']+=1
 def deep(T,left,M):
  r=rank(M);counts[r]+=1
  if r==16:return
  if r==15 or not left:
   K=exact(M)
   if not K:return
   if len(K)==1:evaluate(K[0]);return
   if not left:unknown[M]=len(K);return
  _,j,G=left[0]
  for k in G:
   u=list(M);u[k]|=star[j];deep(T,left[1:],tuple(u))
 for v in cc:
  M=[0,0,0];xs=[]
  for j in range(2,30):
   g=[k for k,m in enumerate(v)if m>>j&1];assert g
   if len(g)==1:M[g[0]]|=star[j]
   else:xs.append((len(g),j,g))
  deep(v,sorted(xs),tuple(M))
 print('PASS antipodal 28 targets all112 modular maximal triple covers exact assignment tree visits by rank',counts,'physical nonaffine row rays',len(numeric),'residual free families',Counter(unknown.values()),flush=True)
 (h/'three_source_28_physical_rays.json').write_text(json.dumps({'rays':[[[str(a),str(b)]for a,b in v]for v in sorted(numeric)],'open':[[list(m),n]for m,n in unknown.items()]},separators=(',',':'))+'\n')
if __name__=='__main__':go()

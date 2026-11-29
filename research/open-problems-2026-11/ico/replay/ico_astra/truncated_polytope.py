"""Do the two new facet rows of the geometric 28-vertex convex hull fit the 11-component right factor? Exact hull and cone checks."""
from left_fiber import *
from construct_ico import cross,diff,neg
from collections import Counter

def run_new():
 S,J,F0=run();Vert=[vs[j]for j in J];fac={}
 for i,j,k in combinations(range(len(Vert)),3):
  n=cross(diff(Vert[j],Vert[i]),diff(Vert[k],Vert[i]));
  if all(x==O for x in n):continue
  h=dot(n,Vert[i]);ss=[sub(h,dot(n,v))for v in Vert];sg={sign(z)for z in ss}
  if sg not in ({0,1},{0,-1}):continue
  if -1 in sg:ss=[neg(z)for z in ss];n=tuple(neg(z)for z in n);h=neg(h)
  N=tuple(div(x,h)for x in n);fac.setdefault(N,(tuple(div(x,h)for x in ss),tuple(j for j,z in enumerate(ss) if z==O)))
 old=[tuple(div(x,F[f][1])for x in F[f][0])for f in fs];extra=[(n,s,z)for n,(s,z)in fac.items() if n not in old];print('geometric facets',len(fac),Counter(len(z)for s,z in fac.values()),'old inherited',len(fac)-len(extra),'new',len(extra),flush=True);VV=[b for a,b in F0];goods=[]
 for n,s,z in extra:
  ok=[k for k in range(11)if all(VV[k][j]==O for j in z)];ind,_=ref([VV[k] for k in ok]);r=len(ind);vecs=[]
  for K in combinations(ok,r):
   A=[[VV[k][j]for k in K]+[s[j]] for j in ind];P,T=ref(A)
   if P!=list(range(r)):continue
   vals=[t[-1]for t in T];
   if any(sign(x)<0 for x in vals):continue
   def value(j):
    a=O
    for k,x in zip(K,vals):a=add(a,mul(x,VV[k][j]))
    return a
   if all(value(j)==x for j,x in enumerate(s)):
    a=[O]*11
    for k,x in zip(K,vals):a[k]=x
    vecs.append(a)
  print('normalized new facet',n,'allowed label count',len(ok),'row representations',len(vecs),'rank/aug',r,matrix_rank([VV[k]for k in ok]+[s]),flush=True);goods.append(vecs)
 if all(goods):
  M=[];Uold=[a for a,b in F0];Snew=[]
  for n,(s,z) in fac.items():
   if n in old:
    i=old.index(n);rw=[div(a[i],F[fs[i]][1])for a in Uold]
   else:rw=goods[next(i for i,(n0,_,_)in enumerate(extra)if n0==n)][0]
   M.append(rw);Snew.append(s)
  for i,s in enumerate(Snew):
   for j,x in enumerate(s):
    L=O
    for k in range(11):L=add(L,mul(M[i][k],VV[k][j]));
    assert L==x
  def strf(x):return [str(x[0]),str(x[1])]
  q={'vertices_original':J,'facet_normals':[[strf(x)for x in n]for n in fac],'U':[[strf(x)for x in a]for a in M],'V':[[strf(x)for x in b]for b in VV]};(here/'truncated28_geometric_extension11.json').write_text(json.dumps(q)+'\n');print('TRUE 28-vertex geometric-hull 11-term extended formulation verified',flush=True)
if __name__=='__main__':run_new()

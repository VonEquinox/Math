"""Direct finite-field number-pair audit of an explicit nonhomothetic Minkowski decomposition of the regular icosidodecahedron."""
from minkowski_directions import *
from residual_screen import div
from construct_ico import dot,mul,neg,sign,cross
from fractions import Fraction as Fr
from collections import Counter
def conj(x):return (x[0]+x[1],-x[1])
def addvec(x,y):return tuple(add(a,b)for a,b in zip(x,y))
def scale(x,y):return tuple(mul(x,a)for a in y)
def make():
 F0,T,P,G,A,pi,re=run();unit=(Fr(1,2),0);eps=(Fr(1,16),0);CN=[tuple(conj(div(v,F[fs[f]][1]))for v in F[fs[f]][0])for f in T];W=[add(unit,mul(eps,v[0]))for v in CN];assert len(set(W))>=3 and all(sign(x)>0 and sign(sub(U,x))>0 for x in W)
 assert len(ref([[U,*v]for v in CN])[0])==4
 for k in range(3):
  for r in A:
   assert dot(r,[v[k]for v in CN])==O
 vt={0:(O,O,O)};adj={i:[]for i in range(30)}
 for (i,j),(p,t)in G.items():adj[i].append((j,T.index(t)));adj[j].append((i,T.index(t)))
 q=[0]
 while q:
  i=q.pop()
  for j,t in adj[i]:
   v=addvec(vt[i],scale(W[t],diff(vs[j],vs[i])))
   if j in vt:assert vt[j]==v
   else:vt[j]=v;q.append(j)
 a=[vt[i]for i in range(30)];b=[diff(v,x)for v,x in zip(vs,a)];assert len(set(a))==len(set(b))==30
 H=[];cnt=0
 for f in fs:
  N,h,sl=F[f];hA=dot(N,a[f[0]]);hB=dot(N,b[f[0]]);assert add(hA,hB)==h
  assert all(sign(sub(hA,dot(N,v)))==(0 if i in f else 1)for i,v in enumerate(a))
  assert all(sign(sub(hB,dot(N,v)))==(0 if i in f else 1)for i,v in enumerate(b))
  H.append((N,h))
 for i,x in enumerate(a):
  for j,y in enumerate(b):
   v=addvec(x,y)
   if i==j:assert v==vs[i]
   for normal,h in H:assert sign(sub(h,dot(normal,v)))>=0;cnt+=1
 j0=T[0];edge=[(i,j)for (i,j),(p,t)in G.items()if t==j0][0]
 print('VALIDATED explicit A+B=P: all',cnt,'slack tests on all 30x30 mixed sums, all 30 diagonal sums realized, both summands attain exactly the original incident vertices at all 32 supporting planes.')
 print('Distinct nonhomothetic edge fractions:',W,'rank of independent 20 edge-scaling restriction system',len(pi),flush=True)
 # facets of conjugate evaluation points: exposed sign sets
 faceset=set()
 for i,j,k in combinations(range(len(CN)),3):
  n=cross(diff(CN[j],CN[i]),diff(CN[k],CN[i]));assert any(h!=O for h in n)
  v=[dot(n,diff(x,CN[i]))for x in CN];sg={sign(t)for t in v}
  if min(sg)>=0 or max(sg)<=0:faceset.add(tuple(t for t,a0 in enumerate(v)if a0==O))
 print('conjugate normal hull exposed facets by size',Counter(map(len,faceset)));assert len(faceset)==12 and all(len(f)==5 for f in faceset)
 # Each zero triangle contract all of its 3 vertices to one. Classify exactly all possible nonzero weak-summand vertex counts from the exposed faces.
 vsizes=Counter()
 subs={()}|{(i,)for i in range(20)}|{tuple(sorted(set(a)&set(b)))for a,b in combinations(faceset,2)if len(set(a)&set(b))==2}|faceset
 for z in subs:
  root=list(range(30))
  def fd(i):
   while root[i]!=i:i=root[i]
   return i
  for t in z:
   f=F0[T[t]];root[fd(f[0])]=fd(f[1]);root[fd(f[0])]=fd(f[2])
  vsizes[len(z),len({fd(i)for i in range(30)})]+=1
 print('vertex numbers by number of collapsed triangle groups and component count',dict(vsizes),flush=True)
 enc=lambda s:[[str(a),str(b)]for a,b in s];(here/'minkowski_nonhomothetic.json').write_text(json.dumps({'coordinate_basis':'a+b*phi','A':[enc(v)for v in a],'B':[enc(v)for v in b],'weights':[list(map(str,w))for w in W]})+'\n')
if __name__=='__main__':make()

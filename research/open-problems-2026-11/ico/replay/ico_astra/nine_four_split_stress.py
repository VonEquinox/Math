"""Native simultaneous stress, using only elementary rational linear algebra. The marked pairs c,d lie on different light planes through a; e on the unique light plane through b. P_h,P_c,P_d normals lie in a-perp, mutually nonparallel. After eliminating the one normal relation their K-weighted group sums coincide up to nonzero scalars. Thus the exact kernel of [K_x,-K_c,0; K_x,0,-K_d] contains a vector with no zero coordinate. Rebuild every marked arrangement before taking native symmetry."""
from eight_physical_mirror_pencils import h,build,neg
from itertools import combinations
from collections import Counter
from functools import lru_cache
from sympy import Matrix
import sys,json
def Krows():
 V,F=build();F=sorted(F)
 A=Matrix([[((1 if len(f)==3 else -1) if v in f else 0)for f in F]for v in range(30)])
 K=Matrix.hstack(*A.T.nullspace());assert K.shape==(30,5) and A.T*K==Matrix.zeros(32,5)
 return [list(K.row(i)) for i in range(30)]
def group():
 R=[list(map(int,l.split()[2:])) for l in(h/'eight_physical_mirrors.dat').read_text().splitlines()[1:]];G={tuple(range(30))};todo=list(G)
 while todo:
  u=todo.pop()
  for p in R:
   t=tuple(p[j]for j in u)
   if t not in G:G.add(t);todo.append(t)
 assert len(G)==120;return sorted(G)
def run():
 V,F=build();anti=[V.index(tuple(map(neg,p)))for p in V];K=Krows();G=group();it=iter((h/'eight_all_external_poles.dat').read_text().splitlines());n,L=map(int,next(it).split());X=[list(map(int,next(it).split()))for _ in range(n)];Z=[set()for i in range(3)];raw=Counter();tiny=Counter();gclasses={}
 for i in range(30):
  j=anti[i];A=Matrix([K[i],K[j]]);assert A.rank()==1
  for j1 in range(i):
   if j1!=j:assert Matrix([K[i],K[j1]]).rank()==2
 @lru_cache(None)
 def yes(x,c,d):
  # 8 real unknowns must all be nonzero. Any coordinate identically zero in kernel implies impossibility.
  P=Matrix.hstack(*(Matrix(K[j]+K[j])for j in x),*(Matrix([-a for a in K[j]]+[0]*5)for j in c),*(Matrix([0]*5+[-a for a in K[j]])for j in d))
  K0=P.nullspace()
  if not K0:return 0
  return int(all(any(v[i]!=0 for v in K0)for i in range(P.cols)))
 @lru_cache(None)
 def yes1(c,d):
  P=Matrix([K[j]for j in (*c,*d)]).T;ns=P.nullspace();return int(all(any(v[i] for v in ns) for i in range(4)))
 for l in it:
  a,b,pol,square,orb=map(int,l.split());A,B=X[a],X[b]
  if A[1]<4 or B[1]<3 or not square:continue
  ma,mb=A[5:],B[5:];A1=[(v,j)for v,j in enumerate(ma)if 0<=v<j];B1=[(v,j)for v,j in enumerate(mb)if 0<=v<j and j==anti[v]];S=set()
  for p in range(30):
   r,t=ma[p],mb[p]
   if r<0 or t<0:continue
   u=mb[r]
   if u>=0 and ma[t]==u and len({p,r,t,u})==4:S.add(tuple(sorted((p,r,t,u))))
  for x in S:
   for c,d in combinations(A1,2):
    for e in B1:
     w=tuple(sorted((*x,*c,*d,*e)))
     if len(set(w))!=10:continue
     Z[0].add(w);raw[0]+=1
     if not yes1(c,d):continue
     Z[1].add(w);raw[1]+=1
     if not yes(x,c,d):continue
     Z[2].add(w);raw[2]+=1
 file0={(tuple(map(int,v[2:]))):i for i,l in enumerate((h/'gale_stress10_orbit_list.dat').open())if(v:=l.split())}
 for i,sets in enumerate(Z):
  seen=set();ok=set();co=0
  for w in sorted(sets):
   if w in seen:continue
   o={tuple(sorted(g[j]for j in w))for g in G};seen|=o;k=file0.keys()&o
   if k:assert len(k)==1;ok|=k
   else:co+=1
  print(i,'labelled configurations before symmetry',raw[i],'distinct source representatives',len(sets),'physical ten-sets',len(seen),'cyclic orbits',len(ok),'noncyclic orbits',co,flush=True)
  if i==2:(h/'nine_four_triple_stress_tens.dat').write_text(''.join(' '.join(map(str,d))+'\n'for d in sorted(ok)))
 assert raw[0]==1134
if __name__=='__main__':run()

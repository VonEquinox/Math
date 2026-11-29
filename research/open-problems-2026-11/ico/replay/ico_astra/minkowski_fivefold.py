"""Compress the 20 points as four cyclic orbits of one explicit order-five affine isometry."""
from minkowski_conjugate import *
from reflection_search import G
def qsum(X):
 r=O
 for x in X:r=add(r,x)
 return r
def go():
 V=set(tuple(tuple(map(Fr,z))for z in v)for v in json.loads((here/'minkowski_twenty_points.json').read_text())['V'])
 mu=tuple(div(qsum(x[i]for x in V),(20,0))for i in range(3));C={diff(v,mu)for v in V};group=[]
 def mx(R,x):return tuple(dot(r,x)for r in R)
 for g in G:
  R=tuple(zip(*(tuple(div(x,(0,2))for x in vs[g[32+j]])for j in(1,3,5))))
  if {mx(R,x)for x in C}!=C:continue
  perm=tuple(g[32+j]for j in range(30));order=next(k for k in range(1,11)if all(__import__('functools').reduce(lambda a,_:perm[a],range(k),j)==j for j in range(30)))
  shift=diff(mu,mx(R,mu));group.append((order,R,shift))
 assert len(group)==10;R,shift=next((r,s)for k,r,s in group if k==5);fun=lambda x:addvec(mx(R,x),shift);rem=set(V);seed=[]
 while rem:
  v0=min(rem,key=lambda x:(sum(abs(float(a))+abs(float(b))for a,b in x),x));seed.append(v0);orb={v0};v=fun(v0)
  while v not in orb:orb.add(v);v=fun(v)
  assert len(orb)==5 and v==v0;rem-=orb
 print('stabilizer 10, orbit sizes four 5; affine generator x -> R x+t. Rows of 2R in Z[phi]:',[[(int(2*a),int(2*b))for a,b in q]for q in R],'translation',[tuple(map(str,z))for z in shift],'seeds',[[tuple(map(str,z))for z in q]for q in seed],flush=True)
if __name__=='__main__':go()

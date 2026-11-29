"""Exact Q(phi) checks for the twelve-inequality equivariant formulation."""
from construct_ico import *
from fractions import Fraction

def ab(v):return v if sign(v)>=0 else neg(v)

def run():
 V,_=build()
 generators=[]
 for k in (1,-1):
  g=(O,(0,k),U)
  generators.extend(g[i:]+g[:i] for i in range(3))
 G=set(generators)
 G|={tuple(map(neg,g)) for g in G}
 N=set()
 for a,b in combinations(generators,2):
  z=cross(a,b)
  assert z not in N
  N.add(z);N.add(tuple(map(neg,z)))
 assert len(N)==30 and N==set(V)
 for v in V:
  h=O
  for g in generators:h=add(h,ab(dot(v,g)))
  assert h==(4,8)
 for r in V:
  for g in G:
   u=mul(dot(g,r),(2,-1))
   out=[]
   for x,y in zip(g,r):
    a,b=mul(u,y)
    assert a%2==b%2==0
    out.append(sub(x,(a//2,b//2)))
   assert tuple(out) in G
 print('PASS: 30 signed normals, common support 4+8phi, all root reflections preserve the six generator axes.')
if __name__=='__main__':run()

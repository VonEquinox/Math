"""The residual vector at a native short support has to vanish on the span of its true transverse rays, and all other target vertices are genuinely balanced. Exactly eight of ten short vertices are 3-slot triangles in five-plane L. Restrict native residual covectors to L. The certain three-slot light circuit is on the different three-plane K, so its covector is nonzero on a generic vector of L. All eight heavy residuals disappear. Exact two-point native moment implies the two light targets are antipodes."""
from nine_53_arith import R
from nine_four_split_stress import Krows
from refined_cnf import *
from reflection_search import vs
from construct_ico import neg
from itertools import combinations
K=Krows();A={tuple(sorted([j,vs.index(tuple(neg(x)for x in q))]))for j,q in enumerate(vs)};D={}
for i,j in combinations(range(30),2):
 u,v=K[i],K[j];assert any(u)and any(v);D[i,j]=all(u[a]*v[b]==u[b]*v[a] for a,b in combinations(range(len(u)),2))
assert {p for p,z in D.items()if z}==A and len(A)==15;assert R=={(0,1,8,1,1):274,(0,0,8,2,1):50}
print('PASS all 324 physical five+three incidence dictionaries force exactly eight true heavy failures on the five-plane, plus two necessarily ANTIPODAL true light targets; native stress two-point dependencies exactly the 15 antipodal pairs out of 435. Actual geometrical realization not asserted.')

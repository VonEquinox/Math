"""Independent Q(sqrt 5) direct validation of geometric 4D optimal witness, ALL distinct supporting facets, twelve-term NMF and optionally the second solver's archived numerical rank-one capacity DRAT instance over intrinsic facets."""
from verify_original17_standalone import *
def verify(deep):
 import sys
 raw=json.loads((h/'original_17_vertices_witness.json').read_text());sv=[[conv(v)for v in r]for r in raw['source_columns']];B=list(zip(*sv));J=json.loads((h/'original17_exact_xc12_nmf.json').read_text());U=[[conv(x)for x in v]for v in J['U']];V=[[conv(x)for x in v]for v in J['V']];VV=[[conv(x)for x in v]for v in J['original_composed_V']];T=list(zip(*[[conv(x)for x in r]for r in raw['target_coefficients']]));S=[[conv(x)for x in r]for r in json.loads((h.parent/'ico_mining/ico_exact.json').read_text())['S']];assert len(U)==32 and len(V)==len(U[0])==12 and len(V[0])==17 and all(sgn(x)>=0 for r in U+V+VV for x in r);vv=list(zip(*V));assert all(dot(u,x)==s for u,r in zip(U,B)for x,s in zip(vv,r));assert all(dot(x,t)==a for r,x in zip(VV,V)for a,t in zip(r,T));assert all(dot(u,x)==s for u,r in zip(U,S)for x,s in zip(zip(*VV),r))
 def norm(x):return tuple(divide(v,next(z for z in x if z!=Z))for v in x)
 bb=[[conv(x)for x in v]for v in json.loads((h/'original_seventeen_facets.json').read_text())['S']];assert {norm(q)for q in B}=={norm(q)for q in bb} and len(B)==len(bb)==32;print('PASS independent sqrt5 arithmetic: all physical row functionals are exactly the 32 physical four-dimensional facets up to positive scaling; 544 exact entries, all factors positive/nonnegative and 960 compositional entries. Thus this T has xc<=12.',flush=True)
 if deep:
  import polar_b17_last_joint as hp
  from fractions import Fraction as FF
  hp.get=lambda _: [[tuple(map(FF,x))for x in v]for v in json.loads((h/'original_seventeen_facets.json').read_text())['S']];hp.run(1,0,True,0,0,'original17_intrinsic_plus_true_complexity');print('PASS independently regenerated intrinsic necessity and checked width11 exclusion: this actual fixed T has exact extension complexity TWELVE. Does not exclude eleven for the original native polytope.',flush=True)
if __name__=='__main__':
 import sys
 verify('--deep'in sys.argv)

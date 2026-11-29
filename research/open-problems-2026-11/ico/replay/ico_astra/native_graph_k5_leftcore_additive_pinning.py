"""Actual cross-section grid from the sole pre-box 4+4 survivor. Unlike a generic support cover, B_j-A_j differences are completely constrained by the actual 10 vertex positions. Solve positive homogeneous scales of the 2×4 core, then inspect necessary nonnegativity at the two genuine dangling targets' zero coordinates, which their unknown scale cannot repair."""
from native_graph_k5_rank4_local import *
from fractions import Fraction as F
from functools import reduce
z=t/'cal2';P=json.load((z/'leftCoreProof.json').open());Q=[[tuple(map(F,a))for a in r]for r in P['vertices']];n,m,g,lim=json.load((z/'leftNativeFinalModels.json').open())[0];assert(n,m)==(4,4)and all(i>=0 for i in g[:8]);eq=[]
for j in(1,2,3):
 for f in range(10):
  q=[O]*8;q[j]=Q[g[j]][f];q[4+j]=neg(Q[g[4+j]][f]);q[0]=neg(Q[g[0]][f]);q[4]=Q[g[4]][f];eq.append(q)
R=null(eq);print('actual 2x4 additive grid rank',matrix_rank(eq),'linear dimension',len(R),flush=True);print('pencil scale signs',[[sign(a)for a in r]for r in R],flush=True)
if len(R)==1:
 r=R[0]
 if sign(r[0])<0:r=list(map(neg,r))
 assert all(sign(q)>0 for q in r);X=[[mul(r[j],q)for q in Q[g[j]]]for j in range(4)];W=[]
 for a in(2,3):
  c=next(j for j in range(4)if g[4*a+j]>=0);q=Q[g[4*a+c]];bad=[]
  for j in range(4):
   for i in range(10):
    if q[i]==O and sign(sub(X[j][i],X[c][i]))<0:bad.append((j,i))
  print('dangling row',a,'mandatory nonnegative obstruction indices',bad,flush=True);W.append(bad)
 print('exact full grid conclusion',bool(any(W)),flush=True)

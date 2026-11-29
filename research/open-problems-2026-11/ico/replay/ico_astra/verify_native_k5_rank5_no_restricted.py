"""Width-9 remainder of any surviving five-node source has genuinely nonminimum ordinary rank on BOTH sides, independent of all twelve tilt choices. Fixed ten rows span dimension four, but contain ten extreme points in the respective fixed projection and in the true rank-five dual cone."""
from pathlib import Path
from residual_screen import *
from itertools import combinations
import json
p=Path(__file__).resolve().parent;t=p/'nativeGraph';Z=json.load((t/'forced233699955_1.json').open());S=[[tuple(v)for v in row]for row in Z['S']];P=json.load((t/'K5rank4_poly.json').open());H=P['axes'];I=[i for i in P['Xrows']if i not in [q[0]for q in P['hinge_rows']]];fixed=[S[i]for i in I];assert len(fixed)==10 and matrix_rank(fixed)==4
def independent(M):
 B=[]
 for r in M:
  if not B or matrix_rank(B+[r])>len(B):B.append(r)
 return B
basis=independent(fixed);solid=independent(S);assert len(solid)==5
J=[]
for j in range(30):
 rows=[fixed[i]for i in range(10)if fixed[i][j]==O]
 if not rows or matrix_rank(rows)<3:continue
 J.append(j)
assert len(J)==10 and len({tuple(i for i in range(10)if fixed[i][j]==O)for j in J})==10
print('PASS the fixed 10-row four-dimensional column cone has at least ten distinct extreme projected target rays, all observed at native columns',sorted(Z['columns'][j]for j in J),flush=True)
for i in I:
 zero=[j for j in range(30)if S[i][j]==O];assert len(zero)==6 and matrix_rank([tuple(r[j]for r in solid)for j in zero])==4
assert len({tuple(j for j in range(30)if r[j]==O)for r in fixed})==10
print('PASS all ten fixed rows are distinct extreme rays of nonnegative cone in common five-dimensional rowspace: each has six zero columns spanning dimension four. If Y=UV with nine labels and rank(Y)=5, rank(U)=5 would project to only four dimensions on the fixed block, impossible by first check; rank(V)=5 puts every right profile inside the common rank-five rowspace, impossible by second check. Thus rank(U),rank(V)>=6. Always rank(U)+rank(V)<=14. Neither restricted-NMF shore can realize a residual solution.',flush=True)

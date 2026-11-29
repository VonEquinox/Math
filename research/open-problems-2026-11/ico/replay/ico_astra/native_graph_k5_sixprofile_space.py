"""If the nine remaining right profiles span dimension six, every one is in a concrete linear subspace of R^30 defined by the ten genuine fixed 6-point facets. This follows from rigorous row-nonsingularity, not from treating optional entries as positive."""
from native_graph_k5_rank4_local import null,p,t
from residual_screen import *
import json
from itertools import combinations
X=json.load((t/'forced233699955_1.json').open());S=[[tuple(z)for z in r]for r in X['S']];P=json.load((t/'K5rank4_poly.json').open());fixed=[i for i in P['Xrows']if i not in {v[0]for v in P['hinge_rows']}];B=[]
for r in S:
 if not B or matrix_rank(B+[r])>len(B):B.append(r)
assert len(B)==5;R=[];w=[];data=[]
for i in fixed:
 J=[j for j,v in enumerate(S[i])if v==O];assert len(J)==6;q=null([[r[j]for j in J]for r in B]);assert len(q)==2;rr=[]
 for a in q:
  f=[O]*30
  for j,v in zip(J,a):f[j]=v
  assert all(dot(r,f)==O for r in B);R.append(f);rr.append(f)
 data.append((i,J,rr))
rank=matrix_rank(R);D=null(R);assert len(D)==30-rank and all(all(dot(q,r)==O for q in R)for r in D);print('PASS common calibration space for a six-dimensional right-shore realization: field rank',rank,'of twenty true linear equations on 30 columns, dimension',len(D),'including the mandatory global five; allowable extra-profile quotient dimension',len(D)-5,'(before nonnegativity).',flush=True)
def enc(x):return [str(q)for q in x]
(t/'K5rank6profileSpace.json').write_text(json.dumps({'rows':fixed,'eq':[[enc(q)for q in r]for r in R],'null':[[enc(q)for q in r]for r in D]},separators=(',',':')))

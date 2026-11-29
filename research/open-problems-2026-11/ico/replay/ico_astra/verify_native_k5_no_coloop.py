"""Verify purely algebraic input needed in the common-coloop argument, from
actual original X row values and the facet rank-four model, plus the
machine-checkable pair-deletion lower bound. Independent ordinary basis in
the ten fixed rows (not the interpolation forms)."""
from native_graph_k5_calibration_families import *
from native_graph_k5_rank4_local import null
from residual_screen import matrix_rank,mul,sub,sign,O,add
import json,subprocess,sys
from itertools import combinations
R=P['Xrows'];ix={v:i for i,v in enumerate(R)};vrows=[i for i in R if i not in fixed];hf={a:b for a,b,*c in P['hinge_rows']};XX=[S[i]for i in fixed];v=list(zip(*XX));assert matrix_rank(XX)==4
for i in vrows:
 Z=[j for j in range(30)if S[i][j]==O];b=[sub(x,y)for x,y in zip(S[i],S[hf[i]])];assert all((y==O)==(x==O)for x,y in zip(S[i],b)) and matrix_rank([v[j]for j in Z])==3 and b!=[O]*30 and matrix_rank([*XX,b])==4
dups=[]
for i,j in combinations(vrows,2):
 rows=[S[h]for h in H]+[S[i],S[j]]
 if matrix_rank(rows)==4:continue
 q=null(list(zip(*rows)));assert len(q)==1 and (i,j)==(13,15);x=q[0];assert x[-1]!=(0,0) and x[-2]!=(0,0);x=[div(v,x[-1])for v in x];assert x==[(0,2),(0,-2),(-1,0),(1,0)];dups.append((i,j))
assert dups==[(13,15)]
for i in (13,15):
 assert min([sign(sub(S[i][j],mul((0,2),S[hf[i]][j])))for j in range(30)])>=0
rr=[[sub(x,mul((0,2),y))for x,y in zip(S[i],S[hf[i]])]for i in (13,15)];assert rr[0]==rr[1] and any(q!=O for q in rr[0])
print('PASS all 12 original zero restrictions have rank3 in the fixed four-space; projected pairs have rank4 except only true axial pair: equal shared cap at 2phi.',flush=True)
subprocess.run([sys.executable,'native_graph_k5_polarpair_eight.py','verify'],check=True)

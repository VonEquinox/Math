"""At each of the 20 all-one true vertices, the old 4-facet normals gain rank if and only if one signed scalar tilt is nonzero. The equator is not falsely treated as exposed. Classify these unavoidable contacts over all 12 real hinge tilts, not merely compatible cap vertices."""
from native_graph_k5_rank4_local import null,V,p,t,O,U,mul,sub,add,dot,sign,matrix_rank,neg
from collections import Counter
from itertools import combinations
import json
P=json.load((t/'K5rank4_poly.json').open());Y=V[0];src=json.load((t/'forced233699955_1.json').open());S=[[tuple(x)for x in r]for r in src['S']];var=[i for i,h,b,c in P['hinge_rows']];side={i:h for i,h,b,c in P['hinge_rows']};H=P['axes'];old=P['Xrows'];E=P['truecols'];A={h:[]for h in H};native={h:[]for h in H}
for j,q in enumerate(E):
 idx=[i for i,r in enumerate(Y)if r[j]==O];assert len(idx)==4;rel,=null(list(zip(*(Y[i]for i in idx))));k={side[old[i]]for i in idx if old[i]in side};assert len(k)==1;h,=k;assert S[h][q]==O and S[next(e for e in H if e!=h)][q]!=O;R=[i for i in var if side[i]==h];v=[O]*6
 for i,c in zip(idx,rel):
  if old[i]in var:v[R.index(old[i])]=c
 assert all(e[1]==0 and e[0]in(-1,0,1)for e in v);A[h].append(v);native[h].append(q)
for h,M in A.items():
 R=[i for i in var if side[i]==h];assert matrix_rank(M)==6;print('five-node body pencil hemisphere hinge',h,'six raw variable rows',R,'all ten exposing equations',[[int(x[0])for x in r]for r in M],flush=True)
 flat={};co={}
 for k in range(11):
  for J in combinations(range(10),k):
   rank=matrix_rank([M[i]for i in J])if J else 0;flat[rank]=max(flat.get(rank,0),k)
   if k>=7 and rank<6:
    N=null([M[i]for i in J])
    if len(N)==1:
     s=tuple(i for i,r in enumerate(M)if dot(r,N[0])!=O);co[s]=N[0]
 weights=tuple(10-flat[6-r]for r in range(1,7));print('minimum possible number of exposed vertices on this side by intrinsic parameter rank 1..6 (generalized real Hamming weights)',weights,'one-dimensional minimal patterns',[(s,len(s))for s in sorted(co)if len(s)==weights[0]],flush=True)

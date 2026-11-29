"""Remove only exactly certified nonnegative positive row/column combinations on each folded submatrix. Solve approximate LP for candidates; certify nonnegative Q(phi) coordinates. Retaining a truly redundant row never spoils an upper bound."""
from native_graph_k5_closed_pencil_fold import *
from scipy.optimize import linprog
import numpy as np
from itertools import combinations
P=t/'K5rank4Fold.json';D=json.load(P.open());outs=[]
def pos(q):return all(sign(x)>=0 for x in q)
def express(v,U,tol=1e-8):
 rr=matrix_rank(U)
 if matrix_rank(U+[v])>rr:return None
 T=np.array([[float(fl(x))for x in q]for q in U]);b0=np.array([float(fl(x))for x in v]);sol=linprog(np.ones(len(U)),A_eq=T.T,b_eq=b0,bounds=(0,None),method='highs')
 if not sol.success:return None
 sel=[j for j,x in enumerate(sol.x)if x>1e-8]
 if not sel:return []if all(x==O for x in v)else None
 def pick(ix):
  B=[U[i]for i in ix]
  if matrix_rank(B)!=len(B)or matrix_rank(B+[v])!=len(B):return None
  c=coord(B,v)
  if not pos(c):return None
  return [[ix[a],[str(z)for z in x]]for a,x in enumerate(c)if x!=O]
 z=pick(sel)
 if z is not None:return z
 for n in range(1,min(rr,len(sel))+1):
  for B in combinations(sel,n):
   z=pick(B)
   if z is not None:return z
 return None
for d,u,v,s in D['states']:
 ir=[i for i in range(len(W))if u>>i&1];jc=[j for j in range(len(W[0]))if v>>j&1];hist=[]
 while True:
  cr=False
  for side in(0,1):
   U=[[W[i][j]for j in jc]for i in ir]
   if side:U=list(map(list,zip(*U)))
   for i,q in enumerate(U):
    B=[j for j in range(len(U))if j!=i];rec=express(q,[U[j]for j in B])
    if rec is None:continue
    org=(jc if side else ir);hist.append([side,org[i],[[org[B[a]],v]for a,v in rec]]);org.pop(i);cr=True;break
   if cr:break
  if not cr:break
 K=[[W[i][j]for j in jc]for i in ir];r=matrix_rank(K);print('fold cost',d,'chain',s,'hard remaining',len(ir),len(jc),'rank',r,'goal <=',9-d,'rank lower',d+r,'new upper <=',d+min(len(ir),len(jc)),flush=True);outs.append({'d':d,'s':s,'r':ir,'c':jc,'hist':hist,'h':[[[[str(z)for z in x]for x in q]for q in K]]})
(t/'K5rank4FoldReduced.json').write_text(json.dumps(outs,separators=(',',':')))

"""A short exact upper bound with three H3 reflections, then six distinct columns."""
from reflection_search import *
from residual_screen import div
from itertools import product

roots=[rt for rt in vs if sign(next(q for q in rt if q!=O))>0]
assert len(roots)==len(P)==15
NT=[tuple(div(x,F[f][1]) for x in F[f][0]) for f in fs] # h_f>0
SL=[[sub(U,dot(n,v)) for v in vs] for n in NT]
ONE=U
assert all(sign(z)>=0 for s in SL for z in s)

def fold_chain(steps):
 rows=list(range(32)); cols=list(range(30)); prods=[]
 for i in steps:
  p,rs,cs=P[i]; root=roots[i]
  n2=dot(root,root)
  for s in (1,-1):
   a=[div(mul((2,0),mul((s,0),dot(NT[rr],root))),n2) if rs[rr]==s else O for rr in rows]
   b=[mul((-s,0),dot(vs[cc],root)) if cs[cc]==-s else O for cc in cols]
   if not(any(z!=O for z in a) and any(z!=O for z in b)):continue
   prods.append((a,b))
  rows=[p[rr] if rs[rr]<0 else rr for rr in rows]
  cols=[p[32+cc] if cs[cc]<0 else cc for cc in cols]
 for cc0 in sorted(set(cols)):
  a=[SL[rr][cc0] for rr in rows];b=[ONE if cc==cc0 else O for cc in cols]
  prods.append((a,b))
 return rows,cols,prods

def main():
 for steps in product(range(15),repeat=3):
  rows=list(range(32));cols=list(range(30))
  for k in steps:
   p,rs,cs=P[k];rows=[p[j] if rs[j]<0 else j for j in rows];cols=[p[32+j] if cs[j]<0 else j for j in cols]
  if len(set(cols))==6 and len(set(rows))==7:break
 else:raise AssertionError('missing witness')
 rows,cols,prods=fold_chain(steps)
 assert len(prods)==12
 assert all(sign(z)>=0 for a,b in prods for z in a+b)
 for i,j in product(range(32),range(30)):
  tot=O
  for a,b in prods:tot=add(tot,mul(a[i],b[j]))
  assert tot==SL[i][j]
 print('12 width replay PASS, mirror indices:',steps,'unscaled root normals:',[roots[i] for i in steps])
 print('residual facet and vertex indices:',sorted(set(rows)),sorted(set(cols)))
if __name__=='__main__':main()

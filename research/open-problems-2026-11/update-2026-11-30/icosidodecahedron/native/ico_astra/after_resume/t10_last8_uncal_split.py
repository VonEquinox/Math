"""At the remaining fixed physical slope, recover the exact rank-one
projective rescalings of all 6 pair profiles. Determine all possible true
separate source rows (point/interval), including exact colored rectangle
zeros. Check the whole affine set of the genuine three-edge residue."""
from t10_colored_receiver import *
from t10_last8_exact_pencil import shape,dot,U1,U2,Z0,add
from collections import Counter
from fractions import Fraction as F
import json
M=(1<<32)-1
SRC={(g,b,tuple(q)):tuple((F(a),F(b))for a,b in x)for g,b,q,r,x in json.loads((P/'t10_last8_fixed_slopes.json').read_text())}
D=json.loads((P/'t10_last8_balanced_grid_candidates.json').read_text())
def check(d,D0,z,bi):
 p,num,g,b,ss,out,gg,pp,nn,x,y=z
 assert p==3 and not out
 U=[tuple(dot(r,bi)for r in shape(m)[0])for m in gg]
 def pos(v):return tuple(v)if sign(next(x for x in v if x!=O))>0 else tuple(neg(x)for x in v)
 U=list(map(pos,U));assert all(sign(x)>=0 for r in U for x in r)
 def grid(U):
  return [[mul((s,0),v)for s,v in zip(uu,col)]for uu in (U1,U2)for col in zip(*U)]
 K=ker(grid(U))
 assert K and len(K)==1
 c=pos(K[0]);assert all(sign(x)>0 for x in c)
 h=[tuple(mul(x,s)for x in r)for r,s in zip(U,c)]
 low=[];cap=[];I=[]
 for i,(a,b,c,d0,e,f)in enumerate(zip(*h)):
  d1=sub(a,d0);lo=d1 if sign(d1)>0 else O
  hi=a
  for v in (b,c):
   if sign(sub(v,hi))<0:hi=v
  fixed=[]
  if not x[0]>>i&1:fixed.append(O)
  if not x[1]>>i&1:fixed.append(d1)
  for j,w0 in enumerate((a,b,c)):
   if not y[j]>>i&1:fixed.append(w0)
  for u in fixed:
   if sign(sub(u,lo))>0:lo=u
   if sign(sub(u,hi))<0:hi=u
  if sign(sub(hi,lo))<0:return 'true exact row split impossible',i,None
  low.append(lo);cap.append(sub(hi,lo))
  if hi!=lo:I.append(i)
 r=[[(u[i],0)for i in I]+[neg(sumq(mul((v,0),w)for v,w in zip(u,low)if v))]for u in A]
 E=[x for j,x in enumerate(r)if not d>>j&1]
 pv,U0=ref(E)
 if len(I) in pv:return 'not even an affine true residue split',len(I),None
 out=[j for j in range(30)if d>>j&1 and len(ref(E+[r[j]])[0])==len(pv)]
 if out:return 'true nonzero triangle all impossible',out,None
 return 'affine residue feasible', (len(I),len(pv)),(low,cap,I,h)
F1=[]
for d,D0,n,z,ty in D:
 p,num,g,b,ss,out,gg,pp,nn,x,y=z
 assert (g,b,tuple(gg))in SRC
 a,b,x=check(d,D0,z,SRC[g,b,tuple(gg)])
 print('true raw 2×3 arrays now numerical, mark',g,a,b,flush=True)
 if x:F1.append([d,D0,z,ty,[[[str(a),str(b)]for a,b in r]for r in x[-1]],x[2],[[str(a),str(b)]for a,b in x[0]],[[str(a),str(b)]for a,b in x[1]]])
print('true fixed slope arrays zero affine residual candidates',len(F1),flush=True)
(P/'t10_last8_exact_splits.json').write_text(json.dumps(F1,separators=(',',':'))+'\n')

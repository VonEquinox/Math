"""Five true main-axis shape profiles pinned exactly (or strict
contradiction if the affine centre violates a row interval).
The real calibration q is also a fixed physical endpoint."""
from t10_last8_exact_pencil import *
from t10_colored_receiver import raw
import json
from fractions import Fraction as F
N=json.loads((P/'t10_last8_fixed_slopes.json').read_text())
S0={(g,b,tuple(q)):tuple((F(a),F(b))for a,b in x)for g,b,q,t,x in N}
def field(x):return tuple(map(F,x))
def put(a):return [[str(w),str(z)]for w,z in a]
from original_eleven_cone_game import A
Q0=[]
for d,D0,z,ty,h,I,lo,cap in json.loads((P/'t10_last8_exact_splits.json').read_text()):
 p,num,g,b,s,o,q,*_=z;H=[tuple(map(field,v))for v in h];lo=list(map(field,lo));cap=list(map(field,cap))
 B=[[((r[i]),0)for i in I]+[neg(sumq(mul((u,0),v)for u,v in zip(r,lo)if u))]for j,r in enumerate(A)if not d>>j&1]
 J,R=ref(B);assert J==list(range(len(I)))
 v=list(lo)
 bad=[]
 for k,i in enumerate(I):
  u=R[k][-1]
  if sign(u)<0 or sign(sub(u,cap[i]))>0:bad.append([i,str(u),str(cap[i])])
  v[i]=add(v[i],u)
 if bad:print('true slope',g,'x coordinate violates actual simplex intervals',bad,flush=True);continue
 x1=tuple(v);x2=tuple(add(w,sub(h0,h1))for w,h0,h1 in zip(x1,H[3],H[0]))
 ys=[tuple(sub(c,w)for c,w in zip(H[j],x1))for j in range(3)]
 ZZ=Z0[g][1];beta=S0[g,b,tuple(q)]
 cal=tuple(dot(row,beta)for row in shape(ZZ[b])[0])
 if sign(next(t for t in cal if t!=O))<0:cal=tuple(neg(t)for t in cal)
 X=[x1,x2,*ys,cal]
 assert all(sign(t)>=0 for x in X for t in x)
 g0=[]
 for x in X:
  vv=tuple(sumq(mul((u,0),w)for u,w in zip(r,x)if u)for r in A)
  g0.append(vv)
 assert g0[0]==g0[1] and g0[2]==g0[3]==g0[4]==tuple(neg(t)for t in g0[0])and not any(g0[-1])
 j=next(k for k in range(30)if d>>k&1)
 if sign(g0[0][j])>=0:
  print('true slope',g,'bad required colored residual sign',g0[0][j],flush=True);continue
 # A physical slot has exact support, not an imposed maximum.
 print('true slope',g,'five exact nonnegative source shapes with nonzero triangle residue',[(i,v)for i,v in enumerate(g0[0])if v!=O],flush=True)
 def norm0(v):
  u=next(x for x in v if x!=O)
  return tuple(div(vv,u)for vv in v)
 X=tuple(map(norm0,X))
 if any(z0[:2]==(d,D0)and z0[2]==X for z0 in Q0):continue
 Q0.append((d,D0,X))
print('deduplicated exact five-source + actual calibrated background',len(Q0),flush=True)
(P/'t10_last8_fixed_five.json').write_text(json.dumps([(d,D0,[put(r)for r in q])for d,D0,q in Q0],separators=(',',':'))+'\n')

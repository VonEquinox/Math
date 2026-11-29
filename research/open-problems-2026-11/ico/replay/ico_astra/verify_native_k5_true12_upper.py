"""Restore the two compulsory ReLU hinges to the exact all-one ten-factor
solution and verify, over Q(phi), all 720 cells of the original derived X5.
The product also furnishes the matching upper bound for every physically
transformed missing K6 node. It is *not* an eleven-source factorization."""
from pathlib import Path
from fractions import Fraction as F
from functools import reduce
import json
from residual_screen import add,mul,sub,sign,O,U,matrix_rank
D=Path(__file__).resolve().parent/'nativeGraph';raw=json.load((D/'forced233699955_1.json').open());X=[[tuple(x)for x in r]for r in raw['S']];k=json.load((D/'K5rank4_poly.json').open());h=k['axes'];m={i:(u,tuple(map(F,a)))for i,u,a,c in k['hinge_rows']};f=json.load((D/'euler_K5rank4_width10_exact.json').open());left0=[[tuple(map(F,x))for x in r]for r in f['U']];right=[[tuple(map(F,x))for x in r]for r in f['V']]+[X[i]for i in h];left=[]
for i in range(24):
 z=[O]*12
 if i in h:z[10+h.index(i)]=U
 else:
  z[:10]=left0[k['Xrows'].index(i)]
  if i in m:u,a=m[i];z[10+h.index(u)]=a
 left.append(z)
assert matrix_rank(X)==5 and all(sign(x)>=0 for r in left+right for x in r)
assert all(X[i][j]==reduce(add,(mul(left[i][k],right[k][j])for k in range(12)),O)for i in range(24)for j in range(30))
fmt=lambda A:[[[str(a),str(b)]for a,b in r]for r in A]
(D/'K5fullX5_exact12.json').write_text(json.dumps({'source':raw['m'],'columns':raw['columns'],'U':fmt(left),'V':fmt(right)},separators=(',',':')))
print('PASS native X5 24x30 ordinary rank 5, EXACT upper 12; restored 12x30 factor and all 720 original entries in Q(phi).',flush=True)

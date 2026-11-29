"""Two-dimensional quotient line incidences constrain polar stress directions. -1 appended to (0,2,4) means their three failed circuits lie on distinct quotient lines."""
from gale_full_vertex_space import ker,ref,O
from construct_ico import mul,add,neg
from residual_screen import div
def physical(D):return [j for j in D if j>=0]
def equations(D,H,A,I):
 base=physical(D);keep=[r for i,r in enumerate(H)if i not in {t for j in base for t in I[j]}]
 if -1 not in D:return keep
 assert base==[0,2,4];Z=list(zip(*ker(list(zip(*A)))));planes=[ker([Z[t]for t in I[j]])[0]for j in base];T=ker(planes);assert len(T)==1
 for j in base:
  zz=[Z[t]for t in I[j]];L=ker(list(zip(*(zz+T))));assert len(L)==1;a,b,c=L[0];assert c!=O
  h=[add(mul(b,x),neg(mul(a,y)))for x,y in zip(A[I[j][0]],A[I[j][1]])];p=next(x for x in h if x!=O);h=[div(x,p)for x in h]
  for scale in [(1,0),(0,1)]:
   vals=[mul(scale,x)for x in h]
   if all(a*b==0 and a in (-1,0,1)and b in(-1,0,1)for a,b in vals):break
  else:raise AssertionError(vals)
  keep.append([int(a+2*b)for a,b in vals])
 return keep

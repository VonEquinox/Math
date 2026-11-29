"""Independent stdlib-only certificate audit, Q(sqrt(5)); no search, endpoint, cone or legacy geometry imports."""
from pathlib import Path
from fractions import Fraction as Q
from itertools import product,combinations
from functools import reduce
import json
h=Path(__file__).resolve().parent
Z=(0,0);ONE=(1,0)
def conv(v):
 a,b=map(Q,v);return a+b/2,b/2
def plus(x,y):return x[0]+y[0],x[1]+y[1]
def minus(x,y):return x[0]-y[0],x[1]-y[1]
def times(x,y):return x[0]*y[0]+5*x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def divide(x,y):
 c,d=y;z=times(x,(c,-d));q=Q(c*c-5*d*d);return z[0]/q,z[1]/q
def dot(x,y):return reduce(plus,(times(a,b)for a,b in zip(x,y)),Z)
def sgn(v):
 a,b=v
 if not a or not b or (a>0)==(b>0):x=a or b
 else:x=(a*a-5*b*b)*(1 if a>0 else -1)
 return (x>0)-(x<0)
def diff(x,y):return tuple(map(minus,x,y))
def cross(x,y):return tuple(minus(times(x[i],y[j]),times(x[j],y[i]))for i,j in[(1,2),(2,0),(0,1)])
def rref(M):
 M=list(map(list,M));r=0;ix=[]
 for j in range(len(M[0])):
  q=next((k for k in range(r,len(M))if M[k][j]!=Z),None)
  if q is None:continue
  M[q],M[r]=M[r],M[q];a=M[r][j];M[r]=[divide(v,a)for v in M[r]]
  for k in range(len(M)):
   if k!=r and M[k][j]!=Z:t=M[k][j];M[k]=[minus(u,times(t,v))for u,v in zip(M[k],M[r])]
  ix.append(j);r+=1
 return M[:r],ix
def run():
 base=json.loads((h.parent/'ico_mining/ico_exact.json').read_text());out=json.loads((h/'original_four_nineteen_witness.json').read_text());S=[[conv(x)for x in y]for y in base['S']];C=[[conv(x)for x in y]for y in out['source_columns']];V=[[conv(x)for x in y]for y in out['target_coefficients']];old=[tuple(times((2,0),conv(x))for x in y)for y in base['vertices']];M=[tuple((int(a),int(b))for a,b in p)for p in old];assert M==old
 ico=[]
 for s,t in product((-1,1),repeat=2):
  p=(Z,(t,t),(2*s,0));ico.extend(p[i:]+p[:i]for i in range(3))
 true={tuple(plus(x,y)for x,y in zip(a,b))for a,b in combinations(ico,2)if dot(diff(a,b),diff(a,b))==(16,0)};assert len(true)==30 and true==set(M)
 FC={}
 for a,b,c in combinations(M,3):
  n=cross(diff(b,a),diff(c,a))
  if n==(Z,Z,Z):continue
  w=dot(a,n);v=[minus(w,dot(p,n))for p in M];sig={sgn(x)for x in v}
  if -1 in sig and 1 in sig:continue
  if -1 in sig:v=[minus(Z,x)for x in v]
  F=tuple(i for i,x in enumerate(v)if x==Z);FC[F]=v
 assert len(FC)==32 and sum(len(f)==3 for f in FC)==20 and sum(len(f)==5 for f in FC)==12
 for row in S:
  f=tuple(i for i,x in enumerate(row)if x==Z);g=FC.pop(f);i=next(i for i,x in enumerate(row)if x!=Z);q=divide(row[i],g[i]);assert sgn(q)>0 and all(x==times(q,y) for x,y in zip(row,g))
 assert not FC
 assert all(sgn(x)>=0 for y in C+V for x in y);assert len(C)==len(V)==19 and len(C[0])==32 and len(V[0])==30
 assert all(dot([r[i]for r in C],[r[j]for r in V])==S[i][j]for i in range(32)for j in range(30))
 T=list(zip(*S));assert all(reduce(plus,col,Z)==conv([128,128])for col in T);_,ix=rref(C);assert len(ix)==5 and len(rref(C+T)[1])==5 and len(rref(T)[1])==4
 B=[sum(1<<j for j,x in enumerate(r)if x!=Z)for r in C];assert all(b&~a for i,a in enumerate(B)for j,b in enumerate(B)if i!=j)
 H,J=rref([[r[i]for i in ix]for r in T]);t=next(i for i in range(5)if i not in J);p=[Z]*5;p[t]=ONE
 for j,r in zip(J,H):p[j]=minus(Z,r[t])
 signs=[sgn(dot([r[i]for i in ix],p))for r in C];assert signs.count(0)==4 and {signs.count(-1),signs.count(1)}=={6,9}
 F=[tuple(j for j,x in enumerate(r)if x==Z)for r in S];D=[]
 for j in range(30):
  di=[(i,(1 if len(f)==3 else -1,0))for i,f in enumerate(F)if j in f];assert len(di)==4
  if any(reduce(plus,(times(r[i],a)for i,a in di),Z)!=Z for r in C):D.append(j)
 assert D==[0,2,23,29]
 print('PASS independent actual golden icosahedron edge centers, full 32-facet hull, 960 exact factorization entries, 19 mutually support-incomparable extreme rays; transverse counts 9+4+6, four true defects, 4D section exact.',flush=True)
if __name__=='__main__':run()

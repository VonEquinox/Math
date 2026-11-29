"""Exact moving-homogeneous-source geometry for the last continuous
width-26 2×3 grid layouts. Every actual raw ray is a piece of a linear
height pencil; true zeros determine a common at most 2D beta subspace.
Use degree-6 rational quadratic determinant gcd, never numerical roots."""
from real_rays import *
from itertools import combinations
from functools import lru_cache
from fractions import Fraction as F
from collections import Counter
from gale_full_vertex_space import U
from polar_threelevel_pencils import add
import json,math,sympy as sp
Z0=json.loads((P/'rank5_all_real_graph_zeros.json').read_text())
D=json.loads((P/'t10_last8_balanced_grid_candidates.json').read_text())
S,G=data0()
def zz(m):return [i for i in range(32)if m>>i&1]
inc=[sum(1<<i for i in range(32)if S[i][j]==O)for j in range(30)]
def dot(a,v):return sumq(mul(x,y)for x,y in zip(a,v))
@lru_cache(None)
def shape(mask):
 j=next(i for i,m in enumerate(inc)if mask&m==m);k=next(i for i in zz(mask)if not inc[j]>>i&1)
 x=tuple(tuple(sub(g[i],mul(div(g[k],S[k][j]),S[i][j]))for g in G[j])for i in range(32))
 # On exact balanced slopes hitting this shape type, equality faces are
 # precisely these linear equations. Permit all signs on remaining rows.
 return x,[x[i]for i in zz(mask)]
U1=[1,-1,0,-1,1,0];U2=[1,0,-1,-1,0,1]
def findK(q,b):
 return ker(sum((list(shape(h)[1])for h in (*q,b)),[]))
def grid(q,X):
 z=[[dot(v,X)for v in shape(h)[0]]for h in q]
 o=[]
 for s in (U1,U2):o.extend([[mul((k,0),v)for k,v in zip(s,r)]for r in zip(*z)])
 return o
t=sp.symbols('t')
def phi(v):return sp.Rational(v[0])+(1+sp.sqrt(5))*sp.Rational(v[1])/2
def det(M):
 K=[list(u)for u in M];det=U;n=len(K)
 for j in range(n):
  t=next((i for i in range(j,n)if K[i][j]!=O),None)
  if t is None:return O
  if t!=j:K[j],K[t]=K[t],K[j];det=neg(det)
  x=K[j][j];det=mul(det,x)
  for i in range(j+1,n):
   if K[i][j]==O:continue
   a=div(K[i][j],x)
   for k in range(j,n):K[i][k]=sub(K[i][k],mul(a,K[j][k]))
 return det
def polys(A,B,J):
 q=[]
 for u in range(7):
  r=[tuple(add(x,mul((u,0),y))for x,y in zip(A[j],B[j]))for j in J]
  q.append(det(r))
 s=sp.Poly(0,t,extension=sp.sqrt(5));tr=sp.Poly(1,t,extension=sp.sqrt(5))
 for u in range(7):
  if q[0]!=O:s+=tr.mul_ground(phi(q[0])/math.factorial(u))
  q=[sub(b,a)for a,b in zip(q[:-1],q[1:])]
  tr*=sp.Poly(t-u,t,extension=sp.sqrt(5))
 return s
def cker(q,b):
 K=findK(q,b)
 assert len(K)<=2
 if not K:return ('no genuine common real slope',None)
 def valid(X):
  M=[(tuple(dot(r,X)for r in shape(h)[0]),h)for h in (*q,b)]
  for a,h in M:
   # This keeps BOTH orientations of each pencil image, but every
   # physically required positive row must be nonzero and signs uniform.
   s={sign(v)for i,v in enumerate(a)if not h>>i&1}
   if s not in [{1},{-1}]:return False
  return True
 if len(K)==1:
  return ('single projective slope exact rank',len(ref(grid(q,K[0]))[0]),valid(K[0]))
 A,B=[grid(q,k)for k in K]
 inf=(len(ref(B)[0]),valid(K[1]))
 curr=sp.Poly(0,t,extension=sp.sqrt(5));seen=set();log=[]
 for r in [0,1,-1,2,-2,3,-3,4,-4,5]:
  rows=[[add(x,mul((r,0),y))for x,y in zip(a,b)]for a,b in zip(A,B)]
  for c in range(len(rows)):
   idx=list(range(c,len(rows)))+list(range(c));a=ref(list(zip(*(rows[j]for j in idx))))[0]
   if len(a)!=6:continue
   J=tuple(sorted(idx[i]for i in a))
   if J in seen:continue
   seen.add(J);d=polys(A,B,J);assert not d.is_zero
   curr=sp.gcd(curr,d)
   log.append((J,d.degree(),curr.degree()))
   if curr.degree()==0:break
  if curr.degree()==0:break
 return ('exact pencil',inf,str(sp.factor(curr.as_expr(),extension=sp.sqrt(5))),len(log),tuple(log))
def run():
 ct=Counter();O0=[]
 for d,D0,n,z,typ in D:
  p,num,g,b,ss,out,gg,*_=z
  Z=Z0[g][1]
  ans=cker(tuple(gg),Z[b]);print('physical mask',d,D0,'atlas',g,'result',ans[:4],flush=True);O0.append((g,b,gg,ans))
 (P/'t10_last8_pencil_ledger.json').write_text(json.dumps(O0,separators=(',',':'))+'\n')
if __name__=='__main__':run()

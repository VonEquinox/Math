"""Exact rank-one cube section audit. Python 3 + SymPy. No optimization solver."""
from itertools import product
import math,sys
import sympy as s
X=s.symbols('x0:4')
pts=sorted((1,*u) for u in product((-1,1),repeat=3))
blocks=[[v for v in pts if sum(t<0 for t in v)%2==k] for k in (0,1)]
def lin(v): return sum(t*x for x,t in zip(X,v))
def primitive(f):
 p=s.Poly(f,X); _,p=p.primitive()
 return p.as_expr() if p.LC()>0 else -p.as_expr()
def chart(f,bs): # f(B X), B's four columns are the point vectors
 return s.Poly(f.subs(dict(zip(X,[sum(X[j]*bs[j][i] for j in range(4)) for i in range(4)])),simultaneous=True),X)
def reciprocal(f,bs):
 p=chart(f,bs); terms=p.terms()
 high=[max(a[i] for a,c in terms) for i in range(4)]
 g=sum(c*math.prod(lin(bs[i])**(high[i]-a[i]) for i in range(4)) for a,c in terms)
 return primitive(g)
def mult(f,bs,D):
 a=chart(f,bs).monoms()
 return [D-max(z[i] for z in a) for i in range(4)]
def run(tmax,idx):
 v=pts[idx]; k=int(v in blocks[1]); f=lin(v); # hyperplane through other three vertices of the orthogonal frame.
 for t in range(1,tmax+1):
  D=s.Poly(f,X).total_degree(); assert D==t*(t+1)//2
  mm={p:m for bs in blocks for p,m in zip(bs,mult(f,bs,D))}
  for j,bs in enumerate(blocks):
   for p in bs: assert mm[p]==((t+1)//2)**2-(p==v) if j==k else mm[p]==(t//2)*(t//2+1)
  assert 4*D-sum(mm.values())==1
  print('marker',v,'t',t,'D',D,'terms',len(s.Poly(f,X).terms()),'m',*(mm[p] for p in pts),flush=True)
  if t<tmax: f=reciprocal(f,blocks[k^(t%2)])
if __name__=='__main__':
 run(int(sys.argv[1]) if len(sys.argv)>1 else 4,int(sys.argv[2]) if len(sys.argv)>2 else 7)

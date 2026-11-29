"""Construct and verify the primitive, fully exact degree 13, coordinate degree 7, sevenfold cube certificate.
No mod-prime or numerical inference. The final check expands ordinary polynomials and Taylor coefficients.
"""
from collections import defaultdict
from itertools import product, permutations
from math import comb, lcm, gcd, prod
from functools import reduce
from pathlib import Path
import sys,json
import sympy as sp
from toric_capped_three import capA

def build(k=7):
 A=capA(k);m=8;ex=[(i,j,h) for h in range(m//3+1) for j in range((m-3*h)//2+1) for i in range(m-3*h-2*j) if 0<=i<m-3*h-2*j];V=[]
 for v in A:
  w=(sum(v),sum(v[i]*v[j] for i in range(3) for j in range(i)),prod(v));V.append([w[0]**i*w[1]**j*w[2]**h for i,j,h in ex]);
 K=sp.Matrix(V).T.nullspace();assert len(A)==31 and len(K)==1 and K[0][0]
 Lam=[e/len(set(permutations(v))) for v,e in zip(A,K[0])];D=lcm(*(int(q.q) for q in Lam));vals=[int(D*q)*(-1)**sum(v) for q,v in zip(Lam,A)];g=reduce(gcd,vals);vals=[q//g for q in vals]
 if vals[0]<0:vals=[-v for v in vals]
 return [[sorted([(v[(j+1)%3]+v[(j+2)%3])//2 for j in range(3)]),c] for v,c in zip(A,vals) if c]

def check(L,k=7):
 raw=defaultdict(int);ds=[0,0,0]
 for b,c in L:
  for a in set(permutations(b)):
   for w in product(*(range(k-x+1) for x in a)):
    t=tuple(x+y for x,y in zip(a,w));raw[t]+=c*(-1)**sum(w)*prod(comb(k-x,y) for x,y in zip(a,w))
 raw={v:c for v,c in raw.items() if c};D=max(map(sum,raw));ds=[max(t[i] for t in raw) for i in range(3)];assert (D,ds)==(13,[7]*3);assert raw[(0,0,0)]!=0
 for b in product(range(2),repeat=3):
  if not any(b):continue
  vals={}
  for a in product(range(k+1),repeat=3):
   if sum(a)>k:continue
   v=sum(c*prod(comb(x,h) if u or x==h else 0 for x,h,u in zip(t,a,b)) for t,c in raw.items() if all(x>=h for x,h in zip(t,a)))
   if v:vals[a]=v
  assert vals and min(map(sum,vals))==k
 print('integer sevenfold: Bernstein orbits',len(L),'raw ordinary monomials',len(raw),'degrees',D,ds,'white',raw[0,0,0],'all 7 exact order 7')
 return raw
if __name__=='__main__':
 path=Path(__file__).parent/'certificate_examples'/'toric_capped_three_k7.json'
 if '--build' in sys.argv:
  L=build();raw=check(L);path.write_text(json.dumps({'k':7,'axis_cap':7,'terms_bernstein_orbits':L},separators=(',',':'))+'\n');print(L)
 else:raw=check(json.loads(path.read_text())['terms_bernstein_orbits'])
 if '--factor' in sys.argv:
  x=sp.symbols('x:3');f=sp.Poly.from_dict(raw,x).as_expr();print('factors',sp.factor(f),flush=True)

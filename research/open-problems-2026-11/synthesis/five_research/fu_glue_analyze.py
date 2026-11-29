import json,re
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from sympy import QQ,exp,pi,I,Poly,symbols
x=symbols('X')
K=QQ.algebraic_field(exp(2*pi*I/12))
Z=[K.convert(exp(2*pi*I/12))**k for k in range(12)]
A=json.loads(Path(__file__).with_name('fu_family_source_table.json').read_text())
ids=[7,9,11,12,13,14,17,19,20,22,23,24,25,27,35,36,38,39,40]
vp=[(0,1,2,3),(1,0,3,2),(2,3,0,1),(3,2,1,0)]
def terms(s):
 c,n=F(0),0
 for t in re.findall(r'[+-]?[^+-]+',s):
  if t.endswith('x'):
   q=t[:-1];n+=int(q) if q not in ('','+','-') else -1 if q=='-' else 1
  else:c+=F(t)
 return n,c
mon={}
def p(i,z):
 k=(i,z)
 if k not in mon:mon[k]=Poly.from_dict({(i,):Z[z]},x,domain=K)
 return mon[k]

def glues(row,a,sgn,pi):
 s=[(0,F(0))]+[terms(i) for i in row[:3]]
 t=[(0,F(0))]+[terms(i) for i in row[3:]]
 t=[(sgn*t[i][0],sgn*t[i][1]) for i in pi]
 cs=min(v[0] for v in s);ct=min(v[0] for v in t)
 s=[p(i-cs,int(12*c*a)%12) for i,c in s]
 t=[p(i-ct,int(12*c*a)%12) for i,c in t]
 a=-t[0]*(t[2]-t[1])*(s[2]-s[0])+t[1]*(t[2]-t[0])*(s[2]-s[1])
 d=s[1]*(t[2]-t[1])*(s[2]-s[0])-s[0]*(t[2]-t[0])*(s[2]-s[1])
 if a.is_zero or d.is_zero:return a,d
 g=a.gcd(d)
 return a.exquo(g),d.exquo(g)

sig=Counter()
gg=[]
for id in ids:
 for a,sgn,pi in product((1,5),(-1,1),vp):
  P,Q=glues(A[id-1],a,sgn,pi)
  sig[len(P.terms()),len(Q.terms())]+=1
  gg.append((id,a,sgn,pi,P,Q))
print('counts',sig)
for id,a,sgn,pi,P,Q in gg:
 if P.degree()>0 and Q.degree()>0 and (len(P.terms())>3 or len(Q.terms())>3):print(id,a,sgn,pi,'deg',P.degree(),Q.degree(),'terms',len(P.terms()),len(Q.terms()))

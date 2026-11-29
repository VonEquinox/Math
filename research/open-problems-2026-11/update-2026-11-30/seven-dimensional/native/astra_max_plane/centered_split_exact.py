"""No direction evaluations. Exact coefficients in the 2+3 or 4+1 split symmetric ring.
For the first degree saving (k, 2k-1) only the 2+3 split and the one top layer remain.
"""
from math import gcd
from functools import reduce
from collections import defaultdict
import itertools,sys,time,json
from pathlib import Path
zero=(0,0,0,0)
def add(p,q,b=1):
 a=p.copy()
 for v,n in q.items():a[v]=a.get(v,0)+b*n
 return {v:n for v,n in a.items() if n}
def mul(p,q):
 a=defaultdict(int)
 for i,n in p.items():
  for j,m in q.items():a[tuple(v+w for v,w in zip(i,j))]+=n*m
 return {i:n for i,n in a.items()if n}
def mon(t):return {tuple(t):1}
def shift_int(p,a):return {t:v*a for t,v in p.items()}
def wtsh(weights,cap):
 if not weights:yield ();return
 for j in range(1+cap//weights[0]):
  for w in wtsh(weights[1:],cap-j*weights[0]):yield (j,)+w
def split(typ,k,theta):
 one=mon(zero);x,b,c,d=[mon(zero[:i]+(1,)+zero[i+1:])for i in range(4)]
 if typ==2:
  weights=(1,2,2,3);es=(add(add(b,c),mul(x,x),-1),add(add(d,mul(x,c)),mul(x,b),-1),add(mul(x,d),mul(b,c)),mul(b,d))
  rad=[one,shift_int(x,-4),shift_int(b,16)]
 else:
  weights=(1,2,3,4);es=(add(b,mul(x,x),-1),add(c,mul(x,b)),add(d,mul(x,c)),mul(x,d))
  rad=[one,shift_int(x,4),shift_int(b,16),shift_int(c,-64),shift_int(d,256)]
 # G=R^theta, R*G'=theta R'*G gives jG_j=Σ((theta+1)i-j)R_iG_{j-i}.
 h=[one]
 for j in range(1,k):
  v={}
  for i in range(1,min(j+1,len(rad))):v=add(v,mul(rad[i],h[j-i]),((theta+2)*i-2*j))
  assert all(t%(2*j)==0 for t in v.values())
  h.append({t:n//(2*j)for t,n in v.items()})
 return weights,es,h
def matrix(k,D):
 import sympy as sy
 even=D%2==0;cap=min(k-1,D//2 if even else (D-5)//2)
 sh=sorted(wtsh((2,3,4,5),cap),key=lambda a:(sum((i+2)*v for i,v in enumerate(a)),a))
 rows=[];model={}
 for typ in (2,4):
  cutoff=(D-typ)//2 if even else (D-5+typ)//2
  if cutoff>=k-1:continue
  weights,es,H=split(typ,k,-1 if even else 1)
  idx={}
  for deg in range(cutoff+1,k):
   for b in wtsh(weights,deg):
    if sum(i*j for i,j in zip(weights,b))==deg:idx[(deg,b)]=len(rows);rows.append((typ,deg,b))
  model[typ]=(es,H,idx,list(range(cutoff+1,k)))
 cols=[]
 for typ,(es,H,idx,levels) in model.items():
  E={zero:mon(zero)}
  if not cols:cols=[{} for a in sh]
  for j,a in enumerate(sh):
   if a!=zero:
    i=next(i for i in range(4)if a[i]);b=list(a);b[i]-=1;E[a]=mul(E[tuple(b)],es[i])
   w=sum((i+2)*v for i,v in enumerate(a))
   for l in levels:
    if l<w:continue
    for b,x in mul(E[a],H[l-w]).items():cols[j][idx[(l,b)]]=x
 A=sy.MutableSparseMatrix(len(rows),len(sh),{(i,j):v for j,c in enumerate(cols)for i,v in c.items()})
 return rows,sh,A
def solve(k,D,save=None):
 import sympy as sy
 from sympy.polys.matrices import DomainMatrix
 t=time.monotonic();rows,sh,A=matrix(k,D)
 print('faithful split-ring integer matrix',k,D,A.shape,'nonzeros',len(A.todok()),flush=True)
 dom=DomainMatrix.from_Matrix(A); ker=dom.nullspace().to_Matrix()
 print('complete rational rank',len(sh)-ker.rows,'nullity',ker.rows,'sec',round(time.monotonic()-t,2),flush=True)
 if not ker.rows:return None
 candidates=[]
 for j in range(ker.rows):
  x=[int(a) for a in ker.row(j)];g=reduce(gcd,x);x=[v//g for v in x]
  if not x[0]:continue
  if x[0]<0:x=[-v for v in x]
  candidates.append(x)
 if not candidates:return None
 x=min(candidates,key=lambda x:(max(map(abs,x)),sum(bool(v)for v in x)))
 assert A*sy.Matrix(x)==sy.zeros(len(rows),1)
 print('white scalar,nonzero coeffs,bits',x[0],sum(bool(v)for v in x),max(abs(v).bit_length() for v in x),flush=True)
 if save:Path(save).write_text(json.dumps({'k':k,'D':D,'centered_squared_jet':[[a,u]for a,u in zip(sh,x)if u],'normalization':x[0]},separators=(',',':'))+'\n')
if __name__=='__main__':solve(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3]if len(sys.argv)>3 else None)

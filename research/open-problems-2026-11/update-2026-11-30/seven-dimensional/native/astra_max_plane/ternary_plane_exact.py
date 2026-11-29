"""Exact native jets on the complex 3×3 torus, in Z[ω], ω²+ω+1=0.
Five-variable real-cube code is not used. Symmetric homogeneous elementary monomials.
"""
import sympy as sp,sys
from itertools import product
from math import gcd
from functools import reduce
from sympy.polys.matrices import DomainMatrix
def prod(a,b):return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]-a[1]*b[1])
def plus(a,b):return (a[0]+b[0],a[1]+b[1])
Z=(0,0);O=(1,0);W=(0,1);W2=(-1,-1)
def add(f,g):
 F=f.copy()
 for t,c in g.items():F[t]=plus(F.get(t,Z),c)
 return {x:y for x,y in F.items()if y!=Z}
def mul(f,g,cap):
 F={}
 for (i,j),a in f.items():
  for (u,v),b in g.items():
   if i+j+u+v>=cap:continue
   s=(i+u,j+v);F[s]=plus(F.get(s,Z),prod(a,b))
 return {x:y for x,y in F.items()if y!=Z}
def matrix(D,ma,mb):
 sh=[(D-2*j-3*l,j,l)for l in range(D//3+1)for j in range((D-3*l)//2+1)]
 stages=[]
 for X,Y,k in [(W,O,ma),(W,W2,mb)]:
  if k<=0:continue
  one={Z:O};x={Z:X,(1,0):O};y={Z:Y,(0,1):O};a=add(add(x,y),one);g=mul(x,y,k);b=add(g,add(x,y));power=[[one] for _ in range(3)]
  for ar,f in zip(power,(a,b,g)):
   for i in range(D):ar.append(mul(ar[-1],f,k))
  cols=[]
  for i,j,l in sh:cols.append(mul(mul(power[0][i],power[1][j],k),power[2][l],k))
  for i in range(k):
   for j in range(k-i):
    for h in [0,1]:stages.append([v.get((i,j),Z)[h]for v in cols])
 M=sp.Matrix(stages) if stages else sp.zeros(0,len(sh));return sh,M
def find(D,ma,mb):
 sh,M=matrix(D,ma,mb);K=DomainMatrix.from_Matrix(M).nullspace().to_Matrix();res=[]
 for row in K.tolist():
  w=sum(x*3**(i+j)for x,(i,j,l)in zip(row,sh))
  if w:res.append((max(abs(x//reduce(gcd,row))for x in row),w,[(p,int(x//reduce(gcd,row))) for p,x in zip(sh,row)if x]))
 print('D,orders,shape,rank,white',D,ma,mb,M.shape,len(sh)-K.rows,bool(res),flush=True)
 if res:print('min coefficients',min(res)[2],flush=True)
 return res
if __name__=='__main__':find(*map(int,sys.argv[1:]))

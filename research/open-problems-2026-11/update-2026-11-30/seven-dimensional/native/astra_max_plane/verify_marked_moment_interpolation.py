"""Independent exact two-variable recovery of a marked target layer from unit-padded signed weights."""
from fractions import Fraction as F
from math import comb,factorial,prod
from random import Random
def fall(x,t):return prod(x-j for j in range(t))
def poly_at(samples,x):
 return sum(y*prod(F(x-b,a-b) for b,_ in samples if b!=a)for a,y in samples)
def gauss(A,y):
 a=[[F(x) for x in r]+[v] for r,v in zip(A,y)];n=len(a)
 for j in range(n):
  i=next(i for i in range(j,n) if a[i][j]);a[j],a[i]=a[i],a[j];u=a[j][j];a[j]=[x/u for x in a[j]]
  for i in range(n):
   if i!=j and a[i][j]:
    z=a[i][j];a[i]=[x-z*w for x,w in zip(a[i],a[j])]
 return [r[-1] for r in a]
def multiply(p,a,b):return [a*p[0]]+[a*p[i]+b*p[i-1]for i in range(1,len(p))]+[b*p[-1]]
def choosepoly(h,t):
 p=[F(1,factorial(t))]
 for s in range(t):p=multiply(p,h-s,-1)
 return p
def recover(I,K,n0,j0,ask):
 dmax=I+len(K)-1;assert max(K)<=j0
 hbase=max(0,dmax-n0)
 cs={}
 for h in range(hbase,hbase+dmax+1):
  H=n0+h;samples=[]
  for j in range(j0,j0+H+1):
   N=H+j+1;w=ask(j,h);mass=N*w-j-F(h,N-1)
   samples.append((j,prod(j+i for i in range(1,H+1))*mass))
  # Newton expansion about j0, then translation by Vandermonde at -j0.
  vals=[y for j,y in samples]; ds=[]
  while vals:
   ds.append(vals[0]);vals=[a-b for a,b in zip(vals[1:],vals[:-1])]
  for u in range(H+1):cs[H,u]=sum(ds[u+t]*(-1)**t*comb(j0+t-1,t) for t in range(H-u+1))
 M={}
 for d in range(dmax+1):
  A=[];y=[]
  for h in range(hbase,hbase+d+1):
   H=n0+h;v=cs[H,H-d]/factorial(H-d);row=[]
   for i in range(d+1):
    t=d-i;coef=choosepoly(H-i,t);z=fall(H-i,t)
    v-=z*sum(coef[l]*M[i,l]for l in range(t));row.append(z*coef[-1])
   A.append(row);y.append(v)
  xs=gauss(A,y)
  for i,v in enumerate(xs):M[i,d-i]=v
 P=[F(1)]
 for k in K:
  if k:P=multiply(P,1,F(-1,k))
 return sum(v*M[I,t]for t,v in enumerate(P))/factorial(I)
if __name__=='__main__':
 R=Random(26781)
 for z in range(15):
  K=sorted(set([0]+R.sample(range(1,12),2+z%2)));I=2+z%3;n0=I+len(K)+1;j0=20+z
  mask={(i,k):R.randint(0,6) for i in range(I+1)for k in K}
  def ask(j,h):
   N=n0+j+h+1
   return (j+F(h,N-1)+sum(F(x*comb(j,k),comb(N-1,i+k)) for(i,k),x in mask.items()))/N
  got=recover(I,K,n0,j0,ask);assert got==mask[I,0],(z,got,mask[I,0])
 print('15 full bivariate exact reconstructions from padded weights, unknown size/deficit table; all recovered target entries')

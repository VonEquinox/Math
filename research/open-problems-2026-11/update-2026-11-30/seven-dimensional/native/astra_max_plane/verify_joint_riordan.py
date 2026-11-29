'''Specialize the entire multi-axis matrix directly using integer polynomials, reduce mod prime, and check all contiguous native Taylor-row determinants. Does not organize by a leading term or use lattice paths.'''
from itertools import product
from math import comb
p=1000000007
def coeffs(U,z,n):
 q=len(U);b=[0]*(n+1)
 for t in range(1,n+1):
  f=[1]+[0]*(t-1)
  for u in U:
   v=[(comb(t+a-1,a)*pow(u,a,p))%p for a in range(t)];f=[sum(f[h]*v[w-h] for h in range(w+1))%p for w in range(t)]
  b[t]=f[-1]*pow(t,-1,p)*pow(z,t,p)%p
 return b
def mul(a,b):return [sum(a[j]*b[i-j] for j in range(i+1))%p for i in range(len(a))]
def rank(m):
 m=[v[:] for v in m];n=len(m)
 for i in range(n):
  t=next((k for k in range(i,n) if m[k][i]),None)
  if t is None:return i
  m[i],m[t]=m[t],m[i];a=pow(m[i][i],-1,p)
  for k in range(i+1,n):
   z=m[k][i]*a%p;m[k]=[(x-z*y)%p for x,y in zip(m[k],m[i])]
 return n
c=0
for d,r in [(1,1),(1,2),(1,3),(2,1),(2,2),(2,3),(2,4),(3,1),(3,2),(3,3),(4,2),(4,3),(5,2)]:
 M=comb(d+r,r)-1;n=M+5
 B=[coeffs([3+j*(j+1)+i for j in range(r)],13+i*i*7+i*17,n) for i in range(d)];one=[1]+[0]*n;allv=[]
 def rec(i,t,v):
  if i==d:
   if t<r:allv.append(v)
   return
  for j in range(t+1):rec(i+1,t-j,v);v=mul(v,B[i])
 rec(0,r,one);assert len(allv)==M
 for off in range(1,6):assert rank([list(t) for t in zip(*(v[off:off+M] for v in allv))])==M,(d,r,off);c+=1
print('PASS',c,'complete joint Taylor minors, d<=5 and r<=4, offsets 1..5.')

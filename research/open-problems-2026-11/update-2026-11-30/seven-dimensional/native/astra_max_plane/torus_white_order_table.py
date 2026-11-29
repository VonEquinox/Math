"""Native Fourier-reduced Hasse exact mod prime rank. Targeted discovery; modular deficiency alone not a proof of a characteristic-zero upper bound."""
from math import comb,ceil
import numpy as np,sys
class Echelon(dict):
 def __init__(self,p):super().__init__();self.p=p
 def add(self,v,commit=True):
  p=self.p
  v=np.array(v,dtype=np.int32)
  for i,u in sorted(self.items()):
   if v[i]:v=(v-int(v[i])*u)%p
  ii=np.flatnonzero(v)
  if ii.size:
   i=int(ii[0])
   if commit:self[i]=v*pow(int(v[i]),-1,p)%p
   return 1
  return 0
def min_degree(a,b,m,ell,p=283):
 N=a*b-1
 white={}
 for j in range(ell+1):white.setdefault((ell-j+a*j)%N,[]).append((ell-j,j))
 cs={c:Echelon(p) for c in white}
 def vec(i,j):return np.array([comb(i,u)*comb(j,v)%p if i>=u and j>=v else 0 for w in range(m) for u in range(w+1) for v in [w-u]],dtype=np.int32)
 V={c:[vec(i,j) for i,j in l] for c,l in white.items()}
 for d in range(ell,(max(a,b)+1)*(m+1)+ell+a+b+4):
  if d>ell:
   for j in range(d+1):
    i=d-j;c=(i+a*j)%N
    if c in cs:cs[c].add(vec(i,j))
  for c,l in V.items():
   if len(l)==1:
    if not cs[c].add(l[0],False):return d
   else:
    tmp=Echelon(p); tmp.update(cs[c])
    if any(not tmp.add(x) for x in l):return d
 raise ValueError((a,b,m,ell))
if __name__=='__main__':
 a,b,M=map(int,sys.argv[1:4])
 for m in range(1,M+1):
  row=[min_degree(a,b,m,l) for l in range(m+1)]
  pred=[a*l+(b-1)*(m-l)+(a-1)*ceil((m-l)/a) for l in range(m+1)]
  print(a,b,m,':',row,'; excess naive product', [p-r for r,p in zip(row,pred)],flush=True)

"""Exact finite-field rank even if a few late columns are dependent. If a panel fails
no in-panel elimination has been committed to A, only row swaps. Complete its tail."""
import sys,time,numpy as np
from five_centered_even_blocks import make
from four_catalan_third import compact_full
def rank(A,p):
 m,n=A.shape;ok,j=compact_full(A,p)
 if ok:return n
 o=(j//96)*96;a=A[o:,o:].astype(np.int32);z=0
 for t in range(a.shape[1]):
  nz=np.flatnonzero(a[z:,t])
  if not len(nz):continue
  target=z+int(nz[0])
  if z!=target:a[[z,target]]=a[[target,z]]
  a[z,t:]=a[z,t:]*pow(int(a[z,t]),-1,p)%p
  a[z+1:,t:] = (a[z+1:,t:]-a[z+1:,t,None]*a[z,t:])%p;z+=1
  if z==len(a):break
 return o+z
def run(k,D,p,ds,per):
 t=time.monotonic();A=make(k,D,p,ds,per);n=A.shape[1];r=rank(A,p);print('full mod rank',r,'of',n,'kernel UPPER BOUND in Q',n-r,'sec',round(time.monotonic()-t,2),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))

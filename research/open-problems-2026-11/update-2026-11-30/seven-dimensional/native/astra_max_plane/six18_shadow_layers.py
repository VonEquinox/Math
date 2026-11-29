"""Exact normalized-parent shadow census; below the native 5D c=7 budget every selected row needs at least five shadow hits, and residual 3-layer patterns are small enough to enumerate without assuming projected maximality."""
from six18_shadow_catalog import masks,E,N,P
from itertools import combinations
import numpy as np,json,sys,time
def build():
 raw,exc=masks();bb=np.unpackbits(raw.view(np.uint8).reshape(-1,8),axis=1,bitorder='little').astype(np.int16);K=np.array([min(s.bit_count(),6-s.bit_count())for s in range(32)]);X=np.array([K==i for i in (1,2,3)]).T;Z=bb[:,:32]@X;H={}
 for i,ss in enumerate(map(tuple,Z)):H.setdefault(ss,[]).append(i)
 return raw,bb,H
def profiles(H,c):
 U=sorted(H,key=lambda x:(sum(x),x));N=17-c;D=np.array((6,15,10))*7-np.array((2,8,6))*c;W=np.array([(1,0,0),(0,1,0),(0,0,1),(1,1,1),(2,1,3),(3,2,3),(5,2,1),(0,1,1),(1,2,3),(2,3,1)],dtype=int);V=np.asarray(U)@W.T;R=D@W.T;M=np.maximum.accumulate(V[::-1],axis=0)[::-1];Q=[];sol=[];vis=0
 def dfs(i,n,d):
  nonlocal vis
  if n==0:
   if d.max()<=0:sol.append(([int(-q)for q in d[:3]],Q.copy()))
   return
  if i==len(U)or np.any(d>n*M[i]):return
  for j in range(n+1):
   if j:Q.append((i,j))
   dfs(i+1,n-j,d-j*V[i])
   if j:Q.pop()
 dfs(0,N,R);print('shadow size signatures',len(U),'active',len({j for e,ss in sol for j,n in ss}),'c',c,'full layer profiles',len(sol),flush=True);return U,sol
if __name__=='__main__':
 raw,B,H=build();U,r=profiles(H,7);print(U,flush=True);print('surviving',sorted({U[j]for e,s in r for j,n in s}),flush=True);open(sys.argv[1],'w').write(json.dumps([[list(map(int,x))for x in U],r],separators=(',',':')))

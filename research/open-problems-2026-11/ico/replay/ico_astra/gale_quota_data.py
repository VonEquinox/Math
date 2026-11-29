'''Integer lower quotas floor(H rho), with every comparison in Z[phi]; nonzero factors at two private opposite corners imply >=rho at each cross. Three true synthetic 5D controls supported too.'''
from refined_cnf import load,O,mul,sign,sub
from functools import lru_cache
from array import array
from pathlib import Path
from itertools import combinations
import sys
H=8192
@lru_cache(None)
def bound(x,y):
 if x==O:return 0
 if y==O or sign(sub(x,y))>0:return H+1
 z=(H*x[0],H*x[1]);lo,hi=0,H+1
 while hi>lo+1:
  m=(lo+hi)//2
  if sign(sub(z,(m*y[0],m*y[1])))>=0:lo=m
  else:hi=m
 return lo

def put(S):
 nf=len(S);n=len(S[0]);sz=n*nf;fms=[sum(1<<i for i,v in enumerate(r)if v==O)for r in S];T=array('H');assert T.itemsize==2
 for f,i in ((f,i)for f in range(nf)for i in range(n)):
  for g,r in enumerate(S):
   for j,x in enumerate(r):T.append(bound(mul(S[f][i],x),mul(S[f][j],S[g][i])))
 T.tofile(open(f'/tmp/ico_quotas{n}.bin','wb'));Path(f'/tmp/ico_quotas{n}.list').write_text(f'{n} {nf} {H}\n'+' '.join(map(str,fms))+'\n');print('exact dyadic quota table',n,nf,len(T),len(set(T)),min(T),max(T),flush=True)

def true_ctrl(k):
 from gale_cyclic_control import face_sets,cross,dot
 if k==0:A=[(i,i*i)for i in range(-2,3)];B=A
 else:A=[(i,i*i if not(0<=i<k)else 30-i*i)for i in range(-3,4)];B=[(-1,1),(0,0),(1,1)]
 W=[(x,y+v,z)for x,y in A for z,v in B];F,N=face_sets(W);ext=[]
 for i in range(len(W)):
  ns=[N[f]for f in F if i in f]
  if any(dot(cross(a,b),c)for a,b,c in combinations(ns,3)):ext.append(i)
 W=[W[i]for i in ext];F,N=face_sets(W);S=[]
 for f in F:
  a=N[f];h=dot(a,W[next(iter(f))]);row=[h-dot(a,v)for v in W];assert max(row)<=0 or min(row)>=0;S.append([(abs(z),0)for z in row]);
 put(S)
if __name__=='__main__':
 S=load(False);put(S);put(list(zip(*S)));
 for k in range(3):true_ctrl(k)

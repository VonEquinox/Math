'''Full local circuit at every target vertex forces every true column of U into the target's support-number (parallel-redrawing) vector space. Enumerate span closures of target incidence blocks; a label not identically zero cannot vanish on a spanning set.'''
from refined_cnf import *
from left_fiber import ref
from construct_ico import U,neg,fl
from collections import Counter
from scipy.optimize import linprog
import numpy as np
import sys,json
def ker(A):
 p,R=ref(A);free=[i for i in range(len(A[0]))if i not in p];return [[U if j==k else neg(R[p.index(j)][k])if j in p else O for j in range(len(A[0]))]for k in free]
def prep(n):
 S=load(False);S=list(zip(*S))if n==32 else S;m=len(S);A=[];B=[]
 for j in range(n):
  J=[i for i in range(m)if S[i][j]==O];B.append(sum(1<<i for i in J));K=ker(list(zip(*[S[i]for i in J])));assert len(K)==len(J)-3
  for k in K:
   row=[O]*m
   for i,x in zip(J,k):row[i]=x
   A.append(row)
 K=ker(A);print('n',n,'parallel support subspace',len(K),'local relation rank',m-len(K),flush=True);return S,B,list(zip(*K))
def scout(n):
 S,B,H=prep(n);m=len(H);D=len(H[0]);h=np.array([[float(fl(x))for x in r]for r in H]);nf=(1<<m)-1; cache={}
 def close(mask):
  if mask not in cache:
   k=[i for i in range(m)if mask>>i&1];V=h[k];q,s,t=np.linalg.svd(V,full_matrices=True);r=sum(s>1.e-7);E=t[r:];cache[mask]=nf if not len(E)else sum(1<<i for i,d in enumerate(np.max(abs(h@E.T),axis=1))if d<1.e-7)
  return cache[mask]
 seen={0};stack=[0];Z=[]
 while stack:
  a=stack.pop();C=sum(1<<j for j,p in enumerate(B) if p&~a==0)
  if a!=0:Z.append((nf^a,C))
  for b in B:
   if not b&~a:continue
   c=close(a|b)
   if c!=nf and c not in seen:seen.add(c);stack.append(c)
 e=[(i,j)for i in range(m)for j in range(n)if S[i][j]!=O];A0=np.array([[1. if(R>>i&C>>j&1)else 0. for R,C in Z]for i,j in e]);d=linprog(np.ones(len(Z)),A_ub=-A0,b_ub=-np.ones(len(e)),bounds=(0,None),method='highs');print('span closure maximal allowed rectangles',len(Z),Counter(c.bit_count()for r,c in Z),'fractional cost',d.fun,flush=True)
 J=[(e[i],x)for i,x in enumerate(-d.ineqlin.marginals)if x>1.e-7];print('dual max entry',max(x for a,x in J),'number',len(J),flush=True)
 (here/f'full_vertex_space{n}.json').write_text(json.dumps({'rect':Z,'dual':J,'primal':[(i,x)for i,x in enumerate(d.x)if x>1.e-7]},separators=(',',':'))+'\n')
if __name__=='__main__':scout(int(sys.argv[1]))

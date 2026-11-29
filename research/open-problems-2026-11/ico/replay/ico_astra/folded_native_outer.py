"""Exact physical outer/inner cone for BOTH shores of the actual 20x17 cost-two folded residual (rank 4). The sixteen and seventeen extreme targets truly require raw positive circuits; never force the four remaining dual edge points to be outer vertices."""
from refined_cnf import load,O
from polar_balanced15_polytope import ref,ker,add,mul,div,sign
from itertools import combinations
from collections import Counter
from pathlib import Path
import json,sys
h=Path(__file__).resolve().parent;one=(1,0)
def dot(x,y):
 z=O
 for a,b in zip(x,y):z=add(z,mul(a,b))
 return z
def evals(X,v):return [dot(r,v)for r in X]
def gen(S):
 m,n=len(S),len(S[0]);piv=ref(S)[0];assert len(piv)==4;X=[tuple(r[i]for i in piv)for r in S];V={};
 for t in combinations(range(m),3):
  K=ker([X[i]for i in t])
  if len(K)!=1:continue
  v=K[0];w=evals(X,v);sg={sign(a)for a in w};assert sg!={0}
  if 1 in sg and -1 in sg:continue
  a=next(z for z in w if z!=O);v=tuple(div(z,a)for z in v);Z=tuple(evals(X,v));assert all(sign(a)>=0 for a in Z);mask=sum(1<<i for i,x in enumerate(Z)if x==O);assert mask not in V or V[mask]==v;V[mask]=v
 rows=tuple(sorted(V));col=[sum(1<<i for i,r in enumerate(S)if r[j]==O)for j in range(n)];inside=[tuple(k for k,r in enumerate(rows)if not (f&~r))for f in col];assert all(inside);rank=[len(ref([X[i]for i in range(m)if z>>i&1])[0])for z in col];assert all((len(p)==1)==(k==3)for p,k in zip(inside,rank));assert set(rank)<={2,3}
 # Every possible facet-zero pattern of a point of the cone in a strictly positive bounded cross section equals an intersection of nonempty generator zero patterns; include the common zero mask. No improper full zero point is allowed.
 faces=set(rows);old=None
 while old!=len(faces):
  old=len(faces);faces|={a&b for a in faces for b in rows}
 assert 0 in faces and all(x in faces for x in col);E=[i for i,u in enumerate(inside)if len(u)==1];print('actual shore matrix',m,n,'all extremal rays of allowing outer cone',len(rows),'true requested extremes',len(E),'other target faces',[(i,u)for i,u in enumerate(inside)if len(u)>1],'exact native zero-pattern count',len(faces),flush=True)
 return dict(rows=rows,cols=col,surface=sorted(faces),requested=inside,extreme=E)
def go():
 S=load(True);d=[gen(S),gen(list(zip(*S)))];assert len(d[0]['extreme'])==17 and len(d[1]['extreme'])==16;f=h/'folded_native_polar_cones.json';f.write_text(json.dumps(d,separators=(',',':'))+'\n')
if __name__=='__main__':go()

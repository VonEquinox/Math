"""Exact-if-found reconstruction by reassigning two or three augmented labels of EVERY plane.
Fixed diagonal (these labels not separated) stays covered; no conclusions from solver infeasibility."""
from itertools import combinations,product
from collections import Counter
from pathlib import Path
import json,sys,warnings,random
import numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
warnings.filterwarnings('ignore',message='Unrecognized options')
P=Path(__file__).parent
def tryit(Z,U,k=6,sec=2):
 j=len(U);T=tuple(i for i in range(8)if i not in U);Z0=Counter((tuple(a[i]for i in T),sum(a[i]for i in U))for a in Z);R=[];par=[]
 for it,((outside,g),ct)in enumerate(Z0.items()):
  y=np.array([1-sum(w for i,w in enumerate(outside)if s>>i&1)for s in range(1<<len(T))],dtype='int32');pp=tuple(sorted(set(y)));V=set()
  for miss in range(j):
   for z in product(pp,repeat=j-1):V.add(z[:miss]+(g-sum(z),)+z[miss:])
  st=set()
  for z in V:
   x=[0]*8
   for i,v in zip(U,z):x[i]=int(v)
   for i,v in zip(T,outside):x[i]=int(v)
   # 2 labels = one orientation, 3 labels = all 3 singleton orientations.
   h=np.concatenate([y==b for b in z[:(1 if j==2 else 3)]])
   kk=h.tobytes()
   if kk in st:continue
   st.add(kk);R.append((tuple(x),h,ct));par.append(it)
 E=np.array([h for x,h,ct in R],dtype=int).T;B=np.vstack([np.array(par)==i for i in range(len(Z0))]).astype(int);A=np.concatenate([E,B]);q=list(Z0.values());lo=[k]*len(E)+q;hi=[np.inf]*len(E)+q
 r=milp(np.zeros(len(R)),integrality=np.ones(len(R)),bounds=Bounds(0,[c for x,h,c in R]),constraints=LinearConstraint(A,lo,hi),options=dict(time_limit=sec,mip_rel_gap=1.,threads=1))
 if r.x is None:return
 u=np.rint(r.x).astype(int);V=Counter({x:int(v)for (x,h,c),v in zip(R,u)if v});T=[sum(c for a,c in V.items()if sum(a[j]for j in range(7)if s>>j&1)==1)for s in range(128)]
 if T[0]!=0 or min(T[1:])<k or sum(V.values())!=len(Z):return
 m=len(Z);D=dict(n=7,k=k,m=m,planes=[dict(den=1,normal=a[:7],mult=c)for a,c in V.items()]);(P/'certificate_examples'/('small7_k%d_m%d_refit.json'%(k,m))).write_text(json.dumps(D,separators=(',',':'))+'\n');print('YES',k,m,U,sorted(Counter(T[1:]).items()),flush=True);return True
def main(f,j,k,seed):
 z=Path(f).read_text().splitlines();Z=[tuple(map(int,h.split()[1:]))for h in z[1:]];assert all(sum(a)==2 for a in Z)
 D=[s for s in range(1,128)if sum(sum(a[i]for i in range(7)if s>>i&1)==1 for a in Z)<k];O=[u for u in combinations(range(8),j)if all(0<sum((s>>i)&1 for i in u)<j for s in D)];random.Random(seed).shuffle(O)
 for ix,U in enumerate(O):
  if tryit(Z,U,k,3 if j==3 else 1):return
 print('none',f,j,len(O),flush=True)
if __name__=='__main__':main(sys.argv[1],*map(int,sys.argv[2:]))

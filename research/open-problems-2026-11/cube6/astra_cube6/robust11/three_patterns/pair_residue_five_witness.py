"""Search integer points in the one congruence-surviving balanced marked target, then independently check native hits."""
from pathlib import Path
from itertools import permutations,combinations_with_replacement
from collections import Counter
import json,numpy as np
from scipy.optimize import milp,Bounds,LinearConstraint
p=Path(__file__).resolve().parent
def rowbits(c):return tuple(int(sum(c[i]for i in range(6)if s>>i&1)==1)for s in range(64))
def bit(S):
 m=sum(1<<i for i in S);return m if m<64 else m^127
rows=[]
for z in combinations_with_replacement(range(7),5):
 c=tuple(1-z.count(i)for i in range(7));d=1-sum(c[:2]);alt=tuple(-v if j<2 else v for j,v in enumerate(c))
 if d and all(v%d==0 and v//d<=1 for v in alt):rows.append(c)
I={c:i for i,c in enumerate(rows)};N=np.array(list(map(rowbits,rows))).T;V=[s for s in range(64)if s!=0 and s!=3]
def gen(gs):
 A={tuple(range(7))};S=set()
 while A!=S:S=set(A);A.update(tuple(g[j]for j in h)for g in S for h in gs)
 return sorted(A)
def cyc(*pts):
 a=list(range(7))
 for i,j in zip(pts,pts[1:]+pts[:1]):a[i]=j
 return tuple(a)
def comp(g,h):return tuple(g[i]for i in h)
a,b,c,d=cyc(0,1),cyc(2,3),cyc(4,5),cyc(4,5,6)
Gr=[[a,b,c,d],[a,b,d],[comp(a,b),c,d],[a,c,d],[b,c,d],[c,d],[a,b],[a,d],[b,d],[comp(a,b),d],[a],[b],[d],[]]
def go(k):
 r=(29*k+11)//12;target=np.full(64,k,dtype=np.int64);target[[0,3]]=0
 for e in [(2,3),(0,2,3),(1,2,3),(4,5,6)]:target[bit(e)]+=1
 for j,gs in enumerate(Gr):
  G=gen(gs);seen=set();orbs=[]
  for l,cc in enumerate(rows):
   if l in seen:continue
   O=sorted({I[tuple(cc[i]for i in g)]for g in G});seen.update(O);orbs.append(O)
  H=np.array([N[:,O].sum(axis=1)for O in orbs]).T;sz=np.array(list(map(len,orbs)));M=np.column_stack([H,target]);T=np.unique(M,axis=0);Tcap=np.row_stack([T[:,:-1],sz]);v=np.r_[T[:,-1],r];f=milp(np.zeros(len(orbs)),bounds=Bounds(0,r//sz),integrality=np.ones(len(orbs)),constraints=LinearConstraint(Tcap,v,v),options={'time_limit':8});print('try',k,j,len(G),f.message,flush=True)
  if f.x is None:continue
  X=np.rint(f.x).astype(int);R=[rows[i]for n,O in zip(X,orbs)for _ in range(n)for i in O];y=np.array([sum(rowbits(u)[s]for u in R)for s in range(64)]);assert np.array_equal(y,target) and len(R)==r and min(X)>=0
  (p/f'pair-free-k{k}-m{r}.json').write_text(json.dumps(dict(k=k,m=r,actual_h=int(y[3]),rows=R,hits=y.tolist()),separators=(',',':')));print('NATIVE',k,r,'h',y[3],Counter(y[V]),flush=True);return True
 return False
if __name__=='__main__':
 import sys
 for k in map(int,sys.argv[1:]):go(k)

"""Target exact 25-plane cover with nontrivial inherent label symmetry.
If no witness, solver status serves as heuristic guidance only."""
from pathlib import Path
import numpy as np,itertools,collections,json,sys,os
from scipy.optimize import milp,Bounds,LinearConstraint
P=Path(__file__).resolve().parent;V=[v for v in range(1,128) if v.bit_count()<=3];idx={v:i for i,v in enumerate(V)};U=[(l.split()[0],int(l.split()[1]))for l in open('cyc10-unit.dat')];A=[v for _,v in U];S=set(A);H=np.fromfile('nonedge.bin','<u8');LM=[sum(1<<i for i,v in enumerate(V)if v.bit_count()==p) for p in (1,2,3)]
for vv in H:
 m=int(vv);w=sum((m&s).bit_count()*l for s,l in zip(LM,(10,2,1)))
 if w<30 or m in S:continue
 A.append(m);S.add(m)
I={m:i for i,m in enumerate(A)};size=len(A);AW=np.array([sum((m&s).bit_count()*l for s,l in zip(LM,(10,2,1)))for m in A]);J=np.array([[(m>>i)&1 for m in A]for i in range(63)],np.int16)
print('all raw supports admissible on elementary weighted budget',size,flush=True)
def build(cycles):
 p=list(range(7))
 for c in cycles:
  for a,b in zip(c,c[1:]+c[:1]):p[a]=b
 perm=[idx[sum(1<<p[i]for i in range(7)if v>>i&1)]for v in V]
 tab=[]
 for k in range(8):
  tab.append([sum(1<<perm[k*8+i] for i in range(8)if k*8+i<63 and v>>i&1) for v in range(256)])
 def im(m):return sum(t[(m>>(8*i))&255]for i,t in enumerate(tab))
 seen=set();O=[]
 for j,m in enumerate(A):
  if j in seen:continue
  o=[];v=m
  while I[v]not in seen:seen.add(I[v]);o.append(I[v]);v=im(v)
  if len(o)*(60-AW[j])<=30:O.append(o)
 rows=[];seen=set()
 for i in range(63):
  if i in seen:continue
  rows.append(i);v=i
  while v not in seen:seen.add(v);v=perm[v]
 size=np.array([len(o)for o in O]);F=np.array([[J[i,o].sum() for o in O]for i in rows],float);wt=np.array([len(o)*(60-AW[o[0]])for o in O]);return size,F,wt,O,rows
def hunt(c):
 s,F,w,O,rv=build(c);n=len(s);M=np.vstack((s,F,w));sys=LinearConstraint(M,np.r_[25,np.full(len(rv),10),0],np.r_[25,np.full(len(rv),np.inf),30]);res=milp(np.zeros(n),integrality=np.ones(n),constraints=sys,bounds=Bounds(np.zeros(n),np.floor(25/s)),options={'time_limit':float(os.getenv('INV_LIMIT',25)),'mip_rel_gap':0})
 print(c,'row orbits',len(rv),'column orbits',n,'status',res.status,flush=True)
 if res.x is not None:
  x=np.zeros(len(A),int)
  for z,o in zip(np.rint(res.x).astype(int),O):x[o]=z
  C=J@x
  if x.sum()==25 and min(x)>=0 and min(C)>=10:
   data=[A[i]for i,n in enumerate(x)for _ in range(n)];json.dump(data,open('upper-10-25-invariant-masks.json','w'));print('EXACT WITNESS',c,collections.Counter(C),flush=True)
for c in [[(0,1,2,3,4)],[(0,1,2,3,4),(5,6)],[(0,1,2,3),(4,5)],[(0,1,2),(3,4,5)],[(0,1),(2,3),(4,5)],[(0,1,2,3)],[(0,1,2),(3,4)],[(0,1,2)],[(0,1),(2,3)],[(0,1)]]:hunt(c)

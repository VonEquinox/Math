"""Find honest 28-sheet (two forbidden poles) primal; never take timeouts as bounds."""
import numpy as np,sys,json,itertools as it
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import csc_matrix
from pathlib import Path
from collections import Counter
p=Path(__file__).resolve().parent;V=[s for s in range(64)if s not in(0,3)]
def cyc(a):return tuple(a[(a.index(j)+1)%len(a)]if j in a else j for j in range(7))
def prod(a,b):return tuple(a[b[i]] for i in range(7))
def sw(i,j):return cyc([i,j])
c1=sw(0,1);c5=cyc([2,3,4,5,6]);c4=cyc([2,3,4,5]);a=sw(2,3);b=sw(4,5);tt=prod(a,b);bb=prod(sw(2,4),sw(3,5));c3=cyc([2,3,4]);glist=[[c1,a,c5],[c1,c5],[c5],[prod(c1,c5)], [c1,c4],[c4],[c1,a,c3],[c3],[c1,tt,bb],[tt,bb],[prod(c1,tt)],[a,b],[c1,a],[tt],[a],[c1],[]]
for only in [True,False]:
 C=[]
 if only:
  for bs in it.combinations(range(11),6):
   c=[];old=-1
   for z in(*bs,11):c.append(1-(z-old-1));old=z
   if (sum(c[:2])==0 and min(c[:2])>=-1)or(sum(c[2:])==0 and min(c[2:])>=-1):C.append((1,tuple(c)))
 else:
  sh=set()
  for l in(p.parents[2]/'astra_clifton4/real_orbits6.tsv').read_text().splitlines():
   d,*z,_=map(int,l.split());sh.add((d,tuple(sorted(z+[2*d-sum(z)]))))
  for d,z in sh:
   for a in set(it.permutations(z)):
    if a[0]+a[1]!=d:C.append((d,a))
 I={z:i for i,z in enumerate(C)};X=np.array([[(s>>i)&1 for i in range(6)]for s in V],int);A=(X@np.array([z[:6]for d,z in C]).T==np.array([d for d,z in C])).astype('int8')
 for g in glist:
  for TR in [False,True]if only else[False]:
   gs=[[I[d,tuple(z[j]for j in s)]for d,z in C]for s in g]
   if TR:gs.append([I[d,tuple((1-sum(z[:2]))*c*(-1 if j<2 else 1)for j,c in enumerate(z))]for d,z in C])
   seen=set();G=[]
   for i in range(len(C)):
    if i in seen:continue
    Q=[i];seen.add(i)
    for x in Q:
     for g1 in gs:
      z=g1[x]
      if z not in seen:seen.add(z);Q.append(z)
    if len(Q)<=28:G.append(Q)
   B=np.array([A[:,js].sum(axis=1)for js in G]).T;cost=np.array(list(map(len,G)));M=np.vstack([B,cost]);L=np.r_[[11]*62,28];U=np.r_[[28]*62,28];r=milp(np.zeros(len(G)),integrality=np.ones(len(G)),constraints=LinearConstraint(csc_matrix(M),L,U),bounds=Bounds(0,28//cost),options={'time_limit':8.})
   print(only,len(g),TR,len(G),r.status,r.x is not None,flush=True)
   if r.x is None:continue
   x=np.rint(r.x).astype(int);assert (M@x>=L).all()and(M@x<=U).all();rs=[C[i]for m,js in zip(x,G)for k in range(m)for i in js]
   h=[sum(sum(z[j]for j in range(6)if s>>j&1)==d for d,z in rs)for s in range(64)];assert h[0]==h[3]==0 and min(h[s]for s in V)>=11 and len(rs)==28
   print('NATIVE',Counter(h),flush=True);(p/'pair-zero-28-native.json').write_text(json.dumps(dict(q=3,rows=rs,hits=h),separators=(',',':')));quit()

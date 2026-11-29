from pathlib import Path
from collections import Counter
from itertools import combinations,permutations
import numpy as np,json,sys,math
from scipy.optimize import milp,Bounds,LinearConstraint
from scipy.sparse import csc_matrix
p=Path(__file__).resolve().parent;rr=[];q=7;V=[s for s in range(64)if s not in(0,q)]
for bs in combinations(range(11),6):
 c=[];old=-1
 for b in (*bs,11):c.append(1-(b-old-1));old=b
 if not ((sum(c[:3])==0 and min(c[:3])>=-1)or(sum(c[3:])==0 and min(c[3:])>=-1)):continue
 rr.append(tuple(c))
assert len(rr)==127
def one(g):return tuple(g(i)for i in range(7))
def cycle(a):return tuple(a[(a.index(i)+1)%len(a)]if i in a else i for i in range(7))
def prod(a,b):return tuple(a[b[i]]for i in range(7))
AA=list(range(3));BB=list(range(3,7))
t=lambda u,v:cycle([u,v]);ca=cycle(AA);cb=cycle(BB);v4=prod(t(3,4),t(5,6));w4=prod(t(3,5),t(4,6));inv=tuple(range(7));s3=[t(0,1),ca];s4=[t(3,4),cb]
G0=[s3+s4,s3+[cb],s3+[v4,w4],[ca,cb],[ca,v4,w4],s3+[v4],[t(0,1)]+s4,s3,[ca],[t(0,1),cb],[cb],[v4,w4],[v4],[t(3,4)],[t(0,1)],[]]
ix={z:j for j,z in enumerate(rr)};A=np.array([[int(sum(z[i]for i in range(6)if s>>i&1)==1)for z in rr]for s in V]);seen=set();ks=list(map(int,sys.argv[1:]))or[30,60,90,120]
for k in ks:
 sol=False
 for yy in [True,False]:
  for gi,P in enumerate(G0):
   guess=[tuple(ix[tuple(z[g[i]]for i in range(7))]for z in rr)for g in P]
   if yy:
    guess.append(tuple(ix[tuple(c*(1-sum(z[:3]))*(-1 if i<3 else 1)for i,c in enumerate(z))]for z in rr))
   ors=[];done=set()
   for i in range(len(rr)):
    if i in done:continue
    x=[i];seenx={i}
    for z in x:
     for f in guess:
      if f[z]not in seenx:x.append(f[z]);seenx.add(f[z])
    done.update(x);ors.append(sorted(x))
   X=np.array([A[:,j].sum(axis=1)for j in ors]).T;w=np.array([len(j)for j in ors]);H=np.vstack([X,w]);Y=np.r_[np.full(62,k),28];res=milp(np.zeros(len(w)),integrality=np.ones(len(w)),bounds=Bounds(0,Y[-1]//w),constraints=LinearConstraint(csc_matrix(H),Y,np.r_[np.full(62,28),28]),options={'time_limit':3.});print(k,yy,gi,len(w),res.status,res.x is not None,flush=True)
   if res.x is None:continue
   x=np.rint(res.x).astype(int);assert np.all(H@x>=Y) and (H@x)[-1]==28
   runs=[(rr[j],int(z))for z,L in zip(x,ors)if z for j in L];N=[sum(z for c,z in runs if sum(c[i]for i in range(6)if s>>i&1)==1) for s in range(64)]
   assert N[0]==N[7]==0 and all(N[s]>=k for s in V)
   (p/'triple-zero-28-native.json').write_text(json.dumps(dict(k=k,planes=runs,hits=N),separators=(',',':')));print('EXACT',k,'sheets',sum(z for c,z in runs),'orbits',gi,yy,flush=True);sol=True;break
  if sol:break

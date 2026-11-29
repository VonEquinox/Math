"""Independently recover all nine projective scales in pure support orbits.
Exact gauge linear obstruction, even before nonnegative box upper bounds."""
from real_rays import *
from original_eleven_cone_game import A
from fractions import Fraction as F
from collections import Counter
import json
S=list(zip(*data0()[0]));basis=ref(S)[0];V=[tuple(z[i]for i in basis)for z in S];I=(F(1),F(0))
ALL=(1<<30)-1

def plus(a,b):return tuple(sumq((x,y))for x,y in zip(a,b))
def sub0(a,b):return tuple(sub(x,y)for x,y in zip(a,b))
def mult(a,b):return tuple(mul(x,b)for x in a)
def amin(a):
 z=a[0]
 for v in a[1:]:
  if sign(sub(v,z))<0:z=v
 return z

def Au(t):return tuple(sumq(mul((a,0),b)for a,b in zip(r,t)if a and b!=O)for r in A)
def lin(T):
 L=[];I=[]
 for y in T:
  a=list(map(F,y))
  for b,i in zip(L,I):
   z=a[i]
   if z:a=[x-z*y for x,y in zip(a,b)]
  p=next((i for i,c in enumerate(a)if c),None)
  if p is not None:L.append([x/a[p]for x in a]);I.append(p)
 return len(L)
def okay(R,c,d):
 T=[[*(r[i]for i in R),*q]for r,q in zip(A,c)];Z=[t for j,t in enumerate(T)if not(d>>j&1)];rr=lin(Z);r0=lin([t[:-2]for t in Z]);
 if rr!=r0:return False
 return all(lin(Z+[t])>rr for j,t in enumerate(T)if d>>j&1)
D=json.loads((P/'t11_grid33_all_projective_direct.json').read_text())
Q=json.loads((P/'t10_s3_pure_coplanar_sets.json').read_text()); F0=[r for k in ('2','3','4')for r in Q[k]]
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge'];wc=Counter();allowed=[];sample=None
if len(D)!=270 or sum(not f for j,f,w in D)!=30:raise RuntimeError('run exhaustive directly native enumeration first')
for J,br,W in D:
 if br:continue
 w=sum(W,[]);L=[]
 for i in range(1,3):
  for j in range(1,3):
   D0=[0]*(len(w));D0[0]=D0[3*i+j]=1;D0[3*i]=D0[j]=-1
   for k in range(4):L.append([mul((a,0),V[z][k])for a,z in zip(D0,w)])
 l=ker(L);assert len(l)==1;l=[div(x,l[0][0])for x in l[0]];assert all(sign(v)>0 for v in l)
 G=[[mult(S[W[i][j]],l[3*i+j])for j in range(3)]for i in range(3)]
 assert all(plus(G[0][0],G[i][j])==plus(G[i][0],G[0][j])for i in range(3)for j in range(3))
 Y=[tuple(amin([G[i][j][r]for i in range(3)])for r in range(32))for j in range(3)];X=[sub0(G[i][0],Y[0])for i in range(3)]
 assert all(sign(z)>=0 for v in X+Y for z in v)
 h=Au(X[0]);R=[r for r in range(32)if all(sign(y[r])>0 for y in Y)];wc['variables',len(R)]+=1
 assert all(Au(v)==h for v in X)and all(Au(v)==tuple(neg(x)for x in h)for v in Y)
 M=sum(1<<j for j in J)
 if sample is None and any(x!=O for x in h):
  cv=lambda x:[[str(a),str(b)]for a,b in x]
  sample=dict(columns=W,scales=[cv(l[3*i:3*i+3])for i in range(3)],X=[cv(x)for x in X],Y=[cv(y)for y in Y],residual=cv(h));
  (P/'t11_grid33_exact_pure_nine_witness.json').write_text(json.dumps(sample,separators=(',',':'))+'\n')
  print('one exact pure-flow projective 3x3',W,'literal scales',l,'initial nonzero',[(i,x)for i,x in enumerate(h)if x!=O],flush=True)
 for f in F0:
  if(f&M):continue
  if len({k for j in range(30)if (f|M)>>j&1 for k in K[j]})<6:continue
  wc[f.bit_count(),'tested']+=1
  if okay(R,h,f):wc[f.bit_count(),'affine']+=1;allowed.append((J,f))
print('pure direct-grid raw slot calibration gauge exact necessary',dict(wc),'remaining',len(allowed),flush=True)
(P/'t11_grid33_pure_gauge_survivors.json').write_text(json.dumps(allowed,separators=(',',':'))+'\n')

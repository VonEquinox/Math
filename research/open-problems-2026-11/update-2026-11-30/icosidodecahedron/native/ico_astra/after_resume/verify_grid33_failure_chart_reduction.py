from real_rays import *
from original_eleven_cone_game import A
from native_global_balance_joint_exact import Gp
from fractions import Fraction as F
from collections import Counter
import json
S,_=data0();SR=[sum(1<<i for i,v in enumerate(z)if v!=O)for z in zip(*S)];D=list(map(tuple,S));D0={z:i for i,z in enumerate(D)}
for cp,_ in Gp:
 rp=[]
 for q in D:
  z=[O]*30
  for j,v in enumerate(q):z[cp[j]]=v
  rp.append(D0[tuple(z)])
 for j in range(30):
  d=tuple(A[cp[j]][rp[i]]for i in range(32));ref0=tuple(A[j]);assert d in (ref0,tuple(-v for v in ref0))
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge'];D=json.loads((P/'grid33_two_small_topology_survivors.json').read_text())

def reach(F,j,a):
 A={a};T=set()
 while A!=T:
  T=set(A)
  for i in F:
   if i!=j and set(K[i])&A:A.update(K[i])
 return A

def valid(F,j):
 a,b=K[j]
 if b not in reach(F,-1,a):return False
 for k in F:
  u,v=K[k];T=reach(F,k,u)
  if v not in T and ((a in T)==(b in T)):return False
 return True

def rank(T):
 L=[];I=[]
 for y in T:
  a=list(map(F,y))
  for b,i in zip(L,I):
   z=a[i]
   if z:a=[x-z*y for x,y in zip(a,b)]
  p=next((i for i,c in enumerate(a)if c),None)
  if p is not None:L.append([x/a[p]for x in a]);I.append(p)
 return len(L)
C=Counter();F0=[]
for J,f in D:
 Q=[i for i in range(30)if f>>i&1];d=len(Q);C['affine',d]+=1
 for c in Q:
  B=[j for j in Q if j!=c];
  if not valid(J,c)or not valid(B,c):continue
  C['coflow',d]+=1
  if d==2:F0.append((d,J,c));continue
  assert len(B)==2
  I=[i for i in range(32)if (SR[B[0]]&SR[B[1]])>>i&1];W=set(J+[c]);E=[[A[j][i]for i in I]for j in range(30)if j not in W];r=rank(E)
  w=[j for j in sorted(W)if rank(E+[[A[j][i]for i in I]])==r]
  print('exact medium arm target',c,'two direct columns',B,'raw rows',len(I),'zero-space rank',r,'mandatory row forced zero',w)
  if not w:F0.append((d,J,c));continue
  C['actual common medium arm excludes',d]+=1
assert C=={('affine',3):3,('affine',2):1,('coflow',3):2,('actual common medium arm excludes',3):2} and not F0
Q=json.loads((P/'t11_rank2_after_q16_198.json').read_text());R=[];CT=Counter()
for n,a,x in Q:
 a=tuple(a)
 if a in ((9,2),(9,1,1)):CT[a]+=1;continue
 R.append((n,a,x))
assert len(Q)==198 and len(R)==90 and CT=={(9,2):84,(9,1,1):24} and max(n for n,_,_ in R)==23
print('PASS all true 9-big cases with 2 or 3 small rows, and dual-target pure 9 earlier. Scoped normalized charts',len(Q),'->',len(R),'removed',dict(CT),'max remaining N',max(n for n,_,_ in R))
(P/'t11_rank2_after_calibrated_3x3_90.json').write_text(json.dumps(R,separators=(',',':'))+'\n')

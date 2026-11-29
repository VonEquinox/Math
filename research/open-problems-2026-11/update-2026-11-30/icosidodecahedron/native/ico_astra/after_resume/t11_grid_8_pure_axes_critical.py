from real_rays import *
from original_eleven_cone_game import A
from native_global_balance_joint_exact import Gp
from itertools import combinations, product
from fractions import Fraction as F
from collections import Counter
from math import gcd
import json
S,_=data0();D=list(map(tuple,S));D0={z:i for i,z in enumerate(D)}
ALL=(1<<30)-1
def ib(q):
 while q:
  p=q&-q;q^=p;yield p.bit_length()-1
def im(q,p):return sum(1<<p[k]for k in ib(q))
Y=[]
for cp,_ in Gp:
 rp=[];sig=[]
 for q in D:
  z=[O]*30
  for j,v in enumerate(q):z[cp[j]]=v
  rp.append(D0[tuple(z)])
 for j in range(30):
  d=tuple(A[cp[j]][rp[i]]for i in range(32));ref0=tuple(A[j]);assert d in (ref0,tuple(-v for v in ref0));sig.append(1 if d==ref0 else -1)
 Y.append((cp,rp,sig))
C=Counter();Z=[]
for l in (P/'t11_grid_8_pure_common_axis_candidates.dat').open():
 q,f,*R=map(int,l.split());C['actual',f.bit_count()]+=1
 if any((im(q,p),im(f,p))<(q,f)for p,r,s in Y):continue
 C['orbit',f.bit_count()]+=1;Z.append((q,f,R))
print('GRID masks orbits',dict(C),len(Z),flush=True)
def elim(z,Y):
 for k,row in Y:
  if not z[k]:continue
  z=[row[k]*a-z[k]*b for a,b in zip(z,row)]
  d=gcd(*z)
  if d>1:z=[a//d for a in z]
 return z
@lru_cache(None)
def domain(h,f):
 I=list(ib(h));Y=[]
 for j in ib(ALL^f):
  z=elim([A[j][i]for i in I],Y)
  k=next((k for k,a in enumerate(z)if a),None)
  if k is not None:Y.append((k,z))
 return all(any(elim([A[j][i]for i in I],Y))for j in ib(f))
K0=json.loads((H/'ten_nine/k6Native.json').read_text());K=K0['edge'];M0=K0.keys();print('edge labels',M0,flush=True)
T0=[];Z0=[]
for q,f,R in Z:
 if not all(domain(h,f)for h in R):continue
 C['orbit exact affine',f.bit_count()]+=1
 J=list(ib(f));N=[list(ib(h)) for h in R];T=[]
 for p in product((1,-1),repeat=len(J)-1):
  p=(1,*p)
  possible=[[all(any(A[j][i]==s*c for i in h)for j,c in zip(J,p)) for s in (1,-1)] for h in N]
  for m,n in ((2,4),(3,3)):
   for U0 in combinations(range(6),m):
    U=set(U0)
    for rr in (0,1):
     if all(possible[i][rr^(i not in U)]for i in range(6)):
      T.append((m,U0,rr,p));Z0.append((q,f,R,m,U0,rr,p))
 if T:
  C['orbit signs',f.bit_count()]+=1;C['total roles',f.bit_count()]+=len(T);T0.append((q,f,R,T))
print('exact affine supports and row signs',dict(C),flush=True)
(P/'t11_grid_8_pure_axes_critical.json').write_text(json.dumps(T0,separators=(',',':'))+'\n')

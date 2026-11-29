"""Trace type catalogue for two actual original cut-contained noncuts.
The (2/3,2/3) branch differs from (2/3,[29/60,8/15]) and is not merged by rounding."""
from pathlib import Path
from fractions import Fraction as F
from math import comb,gcd
from collections import Counter
from itertools import combinations
from seven19_promotion_joint_capacity import CUT,hit,cube,sig,walsh,six_values,types
A=Path(__file__).resolve().parent
def rel():
 S=set()
 for l in (A.parent/'astra_clifton4/real_orbits6.tsv').read_text().splitlines():
  d,*x,trace=map(int,l.split())
  for u in range(64):
   k=d-sum(x[i]for i in range(6)if u>>i&1);y=[-a if u>>i&1 else a for i,a in enumerate(x)]
   if k<0:y=[-z for z in y];k=-k
   y=tuple(sorted(y));g=gcd(k,*y);assert g==1
   if k==0:y=min(y,tuple(-x for x in reversed(y)))
   S.add((k,y))
 print('all affine-maximal 6-cube normals up to permutation, incl through old relative origin',len(S),flush=True)
 X=[]
 for d,a in sorted(S):
  V=[u for u in range(64)if sum(a[i]for i in range(6)if u>>i&1)==d];w=sum((F(1,7*comb(6,x.bit_count()))for x in V),F(0))*420
  if w<203 or w>224:continue
  h=sum(1<<min(1|(u<<2),254^(u<<2))for u in V)
  if set(e for e in CUT if h&CUT[e]==h)!={(0,1)}:continue
  X.append((d,a,h,int(w)))
 print('necessary maximal raw second promotion at weight 203..224 scopes',len(X),Counter(r[3]for r in X),flush=True)
 for x in X:print(x[:2],x[3],sig(x[2]),flush=True)
 return X
if __name__=='__main__':rel()

def spectra():
 E=CUT[0,1]&~CUT[2,3];T=rel();assert len(T)==1 and T[0][3]==224
 H=T[0][2];I=[255^(1<<i)^(1<<j)for i,j in combinations(range(8),2)]
 assert Counter(walsh(H,i)for i in I)=={0:27,-24:1}
 allowed=[]
 for l in (A/'seven_augmented_orbits.tsv').read_text().splitlines()[1:]:
  d,*a=map(int,l.split()[:9]);h=sum(1<<s for s in range(1,128)if sum(a[j]for j in range(7)if s>>j&1)==d);z=sig(h)
  g=sum(u*v for u,v in zip((60,10,4,3),z))
  if 343<=g<=350:allowed.append(((d,a),z,[walsh(h,j)for j in I]))
 assert len(allowed)==2
 M=six_values();G=types();cut0=next(d for s,a,d in G if s==(1,1,1,1,1,1));U=[(s,d)for s,a,d in G if s!=(1,1,1,1,1,1)]
 for label,H0 in [('both equality',E),('one balance',H)]:
  for p in (6,7):
   for extra,z,Z6 in [(None,[0]*5,[0]*28)]+(allowed if label=='both equality'else []):
    need=[a+b+c+p*t-d for a,b,c,t,d in zip(sig(E),sig(H0),z,cut0,[56,196,392,245,-7])];w=17-p-bool(extra);res=[];tot=0
    def rec(i,k,z,x):
     nonlocal tot
     if i==len(U)-1:
      v=[g+k*e for g,e in zip(z,U[i][1])];e=v[:4];n=x+(k,)
      if min(e)<0 or v[4]!=e[1]+e[3]-e[0]-e[2]:return
      tot+=1
      if any(7+max(Z6)+min(M[t])+sum((j-(s==t))*max(M[s])for (s,h),j in zip(U,n))< -sum(e) for (t,h),i in zip(U,n)if i):return
      if extra and 7+min(Z6)+sum(j*max(M[s])for (s,g),j in zip(U,n))<-sum(e):return
      if label=='one balance' and (7-24+sum(c*max(M[s])for (s,g),c in zip(U,n)) < -sum(e)):return
      res.append((e,[(s,k)for(s,f),k in zip(U,n)if k]))
      return
     for v in range(k+1):rec(i+1,k-v,[t+v*w for t,w in zip(z,U[i][1])],x+(v,))
    rec(0,w,need,())
    print('TWO RAW FULLMOD',label,p,extra,tot,'six unary survivors',len(res),flush=True)
    for x in res:print('TWO RAW POSS',x,flush=True)
if __name__=='__main__'and 'spectra'in __import__('sys').argv:spectra()

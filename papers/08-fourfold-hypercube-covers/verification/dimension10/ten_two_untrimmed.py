"""Universal two-denominator symplectic formula, reduced to the common 8D section."""
from pathlib import Path
import sys
from itertools import combinations
from functools import reduce
from operator import xor
from collections import Counter
D=Path(sys.argv[1]) if len(sys.argv) == 2 else Path.cwd()
par=lambda x:x.bit_count()&1
def base(x):
 b={};ans=[]
 for y in x:
  s=y
  while s and s.bit_length()in b:s^=b[s.bit_length()]
  if s:b[s.bit_length()]=s;ans.append(y)
 return ans
def span(b):
 s=[0]
 for a in b:s.extend([z^a for z in s])
 return s
def evalL(x,b):return sum(par(x&y)<<j for j,y in enumerate(b))
raw=(D/'n10_two_bad_codes_raw.txt').open();out=[];stats=Counter()
for idx in range(int(raw.readline())):
 q=tuple(map(int,raw.readline().split()))[:7];l=list(map(int,raw.readline().split()));hs=[list(map(int,raw.readline().split()))[1:]for i in l];p=l[-2]^l[-1];L=l[-2];assert p!=0
 if p in l[:13]:stats['p forbidden cut']+=1;continue
 singles={i for i in range(7) if q[i]==1};S0=[i+1 for i in singles];spos=0;Gidx={}
 for t,sz in enumerate(q,1):
  if sz:Gidx[t]=spos
  spos+=sz
 # If B has >=3 positions, require an affine four-set of type B plus singletons, both bad evaluate 1.
 ok=True
 for B in range(1,8):
  if q[B-1]<3:continue
  found=False
  for c in combinations(S0+[B],4):
   if reduce(xor,c,0):continue
   good=sum(1<<Gidx[t]for t in c)
   j=next(yy for yy in range(1024)if evalL(yy,l[:13])==good)
   if par(j&l[-1]) and par(j&L):found=True
  if not found:ok=False
 if not ok:stats['type lemma not used']+=1
 if any(x>=5 for x in q)and len(singles)<=4:stats['long singleton not used']+=1
 e=base(y for y in range(1,1024)if not par(y&p)and not par(y&L));assert len(e)==8
 z=[next(y for y in range(1,1024)if par(y&p)and not par(y&li))for li in l[-2:]]
 A=e+z;assert len(base(A))==10
 def J(x,y):return par(evalL(x,l[:13])&evalL(y,l[:13]))^(par(x&p)&par(y&p))
 B0=[sum(J(x,y)<<j for j,y in enumerate(e))for x in e];F=[sum(J(x,y)<<j for j,y in enumerate(e))for x in z]
 si=[]
 for a in z:
  ei=e+[a];si.append(2+len(base(sum(J(x,y)<<j for j,y in enumerate(ei))for x in ei)))
 if abs(si[0]-si[1])>2:stats['rank mismatch']+=1;continue
 qty=sum(si)//2-1;rB=len(base(B0))
 if not (5<=qty<=9 and rB==qty-2+(qty%2)):stats['ambient support impossible']+=1;continue
 new=[evalL(x,A)for x in l];assert new[-2:]==[512,256]
 H=[[]for _ in new]
 for y in range(1,1024):
  code=evalL(y,new[:13]);wt=code.bit_count()
  if wt>4:continue
  for i in range(13):
   if code>>i&1:H[i].append(y)
  if wt<4:
   for t in range(2):
    if not par(new[13+t]&y):H[13+t].append(y)
 # retain enough physical samples to test every quadratic modulo linear relations; full H also saved for rank
 R=[]
 for hh in H:
  def vec(y):
   h=y|1<<10
   for i,(a,b) in enumerate(combinations(range(10),2)):
    if (y>>a)&(y>>b)&1:h|=1<<(11+i)
   return h
  uu={vec(y):y for y in hh};rr=[uu[v]for v in base(uu)];assert len(rr)<=56;R.append(rr)
 stats['remain q'+str(qty)]+=1;out.append((idx,qty,si,B0,F,new,H,R))
with(D/'n10_two_models_untrimmed.txt').open('w')as f:
 print(len(out),file=f)
 for idx,q,si,B,F,l,H,R in out:
  print(idx,q,*si,*B,*F,file=f);print(*l,file=f)
  for h in H+R:print(len(h),*h,file=f)
print(stats,'final',len(out),'H maximum',max(len(h)for *_,H,R in out for h in H),flush=True)

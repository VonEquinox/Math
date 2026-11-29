"""Necessary order-2 marginal congruences from degree-4 & degree-6 Walsh.
No enumeration of pair/triple support patterns, cuts, or high-plane orientations."""
from itertools import combinations,combinations_with_replacement
from collections import Counter
import numpy as np
from pathlib import Path
import sys
P=Path(__file__).resolve().parent;H=np.fromfile(P/'nonedge.bin','<u8');V=[s for s in range(1,128) if s.bit_count()<=3];F=[x for x in range(1,128)if x.bit_count()==4];T=[tuple(i for i in range(7)if (127^x)>>i&1) for x in F];E=list(combinations(range(7),2));C0=Counter()
def comps(n,s):
 if s==1:yield(n,);return
 for h in range(n+1):
  for r in comps(n-h,s-1):yield (h,)+r
for id,l in enumerate(open(P/(sys.argv[1] if len(sys.argv)>1 else 'e4-orb.in'))):
 u=list(map(int,l.split()));q,e,z=u[:3];lo=u[3:3+q];D=[int(H[j])for j in lo];s4=[7+sum(sum((-1)**((v&f).bit_count())for i,v in enumerate(V)if m>>i&1) for m in D)for f in F];s6=[0]*7
 for m,y in zip([s for s in range(1,128)if s.bit_count()==6],u[-7:]):s6[(127^m).bit_length()-1]=y
 w4=sum(s4)+24*(2*z-(14-q));cand=[(a,b,e-a-b) for a in range(e+1) for b in range(e+1-a) if -5*a-5*b+3*(e-a-b)==w4 and -5*a+3*b-(e-a-b)==sum(s6)];assert len(cand)==1;A,B,C=cand[0];const=B-A-C
 r=[(v+2*const-sum(s6[i]for i in t))for v,t in zip(s4,T)];assert all(x%4==0 for x in r);r=[x//4 for x in r]
 bmod=[(sum(v for t,v in zip(T,r)if i in t)-B)%3 for i in range(7)];rr=[sum(v for t,v in zip(T,r)if i in t and j in t) for i,j in E];k=[(v-const)//2 for v in s6]
 stats=Counter();j0=2*B-sum(bmod)
 if j0>=0 and j0%3==0:
  for b0 in comps(j0//3,7):
   b=[m+3*x for m,x in zip(bmod,b0)]
   if max(b)>B:continue
   for a in comps(A,7):
    c=[bb+cc-aa for aa,bb,cc in zip(a,b,k)]
    if min(c)<0 or max(c)>C:continue
    stats['degrees']+=1;mins=[];maxs=[]
    for m,(i,j) in enumerate(E):
     resid=(b[i]+b[j]-2*c[i]-2*c[j]-rr[m])%3
     mn=max(0,c[i]+c[j]-C);mx=min(c[i],c[j]);mn+=((resid-mn)%3);mx-=(mx-resid)%3
     if mn>mx:break
     mins.append(mn);maxs.append(mx)
    if len(mins)!=21:continue
    stats['pair-box']+=1
    if not all(sum(m for e0,m in zip(E,mins) if i in e0)<=2*c[i]<=sum(m for e0,m in zip(E,maxs)if i in e0) for i in range(7)):continue
    stats['row-capacity']+=1
 print(id,tuple(cand),stats)
 C0.update(stats)
assert not C0['pair-box'];print('PASS: no degree/codegree marginal feasible. TOTAL',C0)

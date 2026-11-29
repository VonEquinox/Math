#!/usr/bin/env python3
"""Exact zero-return kernel for rational-coordinate vectors over a known Q-independent real basis (1,theta_1,...).
Input JSON { "coefficients": [[rational,...],...], "max_loss": integer (optional), "profile_only": bool (optional) }.
Example basis (1,sqrt(5)); real/cyclotomic independence must be known by caller. No numerical algebraic sign evaluation.
The max_loss parameter is a resource guard, never an infeasibility certificate."""
from fractions import Fraction as F
from math import comb,factorial
from collections import Counter
import json,sys

def weight(rows,profile_only=False,max_loss=None):
 c=[tuple(map(F,r)) for r in rows]
 if not c or not len(c[0]) or any(len(r)!=len(c[0]) for r in c):raise ValueError('positive dimension and common nonempty coefficient basis required')
 n=len(c);D=len(c[0]);omit=tuple(F(2*(j==0))-sum(x[j] for x in c) for j in range(D));d=c+[omit]
 def integer(v):return not any(v[1:]) and v[0].denominator==1
 e=[i for i,x in enumerate(d) if not integer(x) or x[0]>=2];k=len(e)
 if not k:return {'n':n,'exceptional':0,'weight':'1','reason':'augmented unit-weight criterion'}
 zeros=sum(not any(x) for x in d);p=sum(integer(x) and x[0]==1 for x in d);a=[-int(x[0]) for x in d if integer(x) and x[0]<0];N=n-zeros
 if N<1:return {'n':n,'weight':'0','reason':'empty trace'}
 prev=0;cur=[F(0)]*D;ret=[];H=[0]*k
 for it in range(1<<k):
  g=it^(it>>1)
  if it:
   diff=g^prev;j=diff.bit_length()-1;v=d[e[j]];sgn=1 if g&diff else -1
   for h in range(D):cur[h]+=sgn*v[h]
  prev=g
  if integer(cur):
   s=int(cur[0]);ret.append((g,g.bit_count(),s))
   if s>0:
    for j in range(k):
     if not g>>j&1:H[j]=max(H[j],s)
 z=min(range(k),key=H.__getitem__);cap=max(-1,min(sum(a),p+H[z]-1));base={'n':n,'active_chart_n':N,'exceptional':k,'omitted_augmented_index':e[z],'best_return_height':H[z],'negative_loss_cap':cap}
 if profile_only:return base
 if cap<0:return dict(base,weight='0')
 if max_loss is not None and cap>max_loss:raise ValueError(f'finite loss budget {cap} exceeds the requested resource guard {max_loss}; no mathematical decision made')
 dp=[Counter() for _ in range(len(a)+1)];dp[0][0]=1;used=0
 for v in a:
  if v>cap:continue
  for j in range(used,-1,-1):
   for s,ct in dp[j].items():
    if s+v<=cap:dp[j+1][s+v]+=ct
  used+=1
 fac=[1]
 for j in range(1,N+1):fac.append(j*fac[-1])
 W=[0]+[fac[j-1]*fac[N-j] for j in range(1,N+1)];num=0
 for mask,l,s0 in ret:
  if mask>>z&1:continue
  for j in range(used+1):
   for loss,ct in dp[j].items():
    units=1-s0+loss
    if 0<=units<=p:num+=ct*comb(p,units)*W[l+j+units]
 return dict(base,weight=str(F(num,fac[N])),returning_subsets_in_chart=sum(not(m>>z&1)for m,_,_ in ret))
if __name__=='__main__':
 a=json.loads(sys.argv[1])if len(sys.argv)>1 else json.load(sys.stdin);print(json.dumps(weight(a['coefficients'],a.get('profile_only',False),a.get('max_loss')),indent=2))

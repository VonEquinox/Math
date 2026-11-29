#!/usr/bin/env python3
"""Standalone bounded-parameter exact decision, with polynomial working space.
Input: rational c_1,...,c_n (binary rational encoding, not necessarily dyadic)
and rational R >= 0. Answers whether n(1-w(c)) <= R.
Use CLI: python linear_threshold_decider.py --r 2 1 1 -3 4/3
Only the one-sided cyclic equality and marked sparse-slot capacity are used.
"""
from fractions import Fraction as F
from collections import Counter
from math import lcm
import argparse,json

def decide(coeff,R):
 c=list(map(F,coeff));R=F(R);n=len(c)
 if n<1 or R<0:raise ValueError('positive dimension and nonnegative threshold required')
 p=c.count(1);u=sum(x.denominator==1 and x>=2 for x in c);t=sum(x.denominator!=1 for x in c)
 d=u+F(t,2);b=u+t
 if d>R:return dict(near=False,certificate_id='first-label-budget',scaled_deficit_lower=str(d))
 giants=[x for x in c if x.denominator==1 and x< -p];q=len(giants);hh=max(0,b-1)
 phi=2+F(3*hh,q+1)+F(hh*(hh-1),(q+1)*(q+2))
 lo=max(q-b*phi,F(q) if not b else d+q-d*phi,F(q,4),d)
 if lo>R:return dict(near=False,certificate_id='giant-stop-budget',scaled_deficit_lower=str(lo))
 exc=[x for x in c if x.denominator!=1 or x>=2 or x< -p]
 o=[int(x) for x in c if x.denominator==1 and -p<=x<=1]
 assert len(exc)==q+b and len(exc)<=6*R and len(exc)+len(o)==n
 dp=[Counter() for _ in range(len(o)+1)];dp[0][0]=1
 for i,x in enumerate(o):
  for k in range(i,-1,-1):
   for s,z in dp[k].items():dp[k+1][s+x]+=z
 fac=[1]
 for k in range(1,n+1):fac.append(k*fac[-1])
 weights=[0]+[fac[k-1]*fac[n-k] for k in range(1,n+1)]
 den=1
 for x in exc:den=lcm(den,x.denominator)
 ex=[x.numerator*(den//x.denominator) for x in exc]
 prev=num=s=j=0
 # No table of exceptional subsets.  Each Gray step changes one tagged item.
 for i in range(1<<len(ex)):
  g=i^(i>>1)
  if i:
   bit=g^prev;idx=bit.bit_length()-1
   if g&bit:s+=ex[idx];j+=1
   else:s-=ex[idx];j-=1
  prev=g;delta=den-s
  if delta%den:continue
  v=delta//den
  if v < -n*p or v>p:continue
  num+=sum(z.get(v,0)*weights[j+k] for k,z in enumerate(dp))
 w=F(num,fac[n]);r=n*(1-w)
 return dict(near=r<=R,certificate_id='streaming-exact-cardinality-sum',exact_weight=str(w),scaled_deficit=str(r),exceptional_count=len(ex))
if __name__=='__main__':
 pa=argparse.ArgumentParser(description=__doc__);pa.add_argument('--r',required=True);pa.add_argument('coeff',nargs='*');pa.add_argument('--file');a=pa.parse_args()
 vals=a.coeff+((open(a.file).read().replace(',',' ').split()) if a.file else [])
 print(json.dumps(decide(vals,a.r),ensure_ascii=False,indent=2))

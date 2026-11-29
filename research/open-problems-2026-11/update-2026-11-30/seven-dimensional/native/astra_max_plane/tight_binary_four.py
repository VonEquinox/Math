"""Exact subset-by-subset congruence enumeration for tight axis budgets. No LP solver needed."""
from itertools import combinations
from math import comb,lcm
from fractions import Fraction as Q
from pathlib import Path
import sys,json

def belongs(n,k,m,positive=True):
 masks=sorted(range(1,1<<n),key=lambda s:(s.bit_count(),s));den=lcm(*(j*comb(n,j)for j in range(1,n+1)));R=den*m-sum(den//i for i in range(1,n+1))*k
 if R<0:return None
 ws={s:den//(s.bit_count()*comb(n,s.bit_count())) for s in masks}; E=[0]*(1<<n);Z=[0]*(1<<n)
 subs={s:[a for a in masks if a!=s and a&s==a]for s in masks};sig=[(-1)**(s.bit_count()-1) if s else 1 for s in range(1<<n)];Z[:]=[k if s.bit_count()==1 else 0 for s in range(1<<n)];V=[s for s in masks if s.bit_count()>=2];T=0
 def dfs(j,R):
  nonlocal T
  if j==len(V):
   T+=1
   if R:return
   x=[0]*(1<<n)
   for s in masks[::-1]:
    x[s]=Z[s]-sum(x[t] for t in masks if t!=s and t&s==s)
    if positive and x[s]<0:return
   assert sum(x)==m and all(sum(x[t]for t in masks if (t&s).bit_count()==1)==k+E[s]for s in masks)
   return {'count':x[1:],'excess':E[1:].copy(),'explored':T}
  s=V[j];h=s.bit_count();v=k+sum(sig[a]*E[a]for a in subs[s]);lo=(-v*sig[s])%h;hi=R//ws[s]
  H=([hi] if j+1==len(V)and hi%h==lo else ([]if j+1==len(V)else range(lo,hi+1,h)))
  for e in H:
   E[s]=e;Z[s]=(v+sig[s]*e)//h
   if positive and (Z[s]<0 or any(Z[a]<Z[s]for a in subs[s])):continue
   ans=dfs(j+1,R-e*ws[s]);
   if ans is not None:return ans
  E[s]=Z[s]=0
 return dfs(0,R)

def solve(n,k,pos=True):
 H=sum(Q(1,i)for i in range(1,n+1));lo=-((-H*k).numerator//(H*k).denominator)
 for m in range(lo,lo+max(10,n+2)):
  x=belongs(n,k,m,pos)
  if x is not None:return m,x
 raise ArithmeticError
if __name__=='__main__':
 n=int(sys.argv[1]);L=lcm(*range(1,n+1)); ans={};base=sum(Q(1,i)for i in range(1,n+1))*L;assert base.denominator==1;print('n,period,increment',n,L,base,flush=True)
 for r in range(1,L+1):
  ms,xx=solve(n,r,False);st=[];k=r
  while True:
   m,w=solve(n,k,True);st.append((k,m));print('r',r,'k,m,stableTarget',k,m,ms+(k-r)//L*base,flush=True)
   ans[k]=w
   if m==ms+(k-r)//L*base:break
   k+=L
 Path(__file__).with_name('certificate_examples').joinpath('tight_binary_n%d.json'%n).write_text(json.dumps(ans,separators=(',',':'))+'\n')

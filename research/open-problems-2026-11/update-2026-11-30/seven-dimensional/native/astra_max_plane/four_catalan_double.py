#!/usr/bin/env python3
"""Exact reduction for deficiency two; first quick full-column minors modulo the indicated prime."""
import sys,time,itertools,math,functools
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from four_catalan_jets import parts,cat
from four_catalan_fast import P
def exactparts(n,t,lo):
 if n==0:
  if not t:yield ()
 elif n==1:
  if t>=lo:yield(t,)
 else:
  for a in range(lo,t//n+1):
   for tail in exactparts(n-1,t-a,a):yield(a,)+tail
def matrix(k,p=P,keep_mod=True):
 L=k-1;cap=L-10;sh=sorted(parts(4,cap),key=lambda a:(sum(a),a));sp=sorted(parts(4,L-2),key=lambda a:(sum(a),a));ki={a:i for i,a in enumerate(sh)};pi={a:i for i,a in enumerate(sp)}
 g=lcm=math.lcm(*(cat(m-1)for m in range(2,L+1)));bb=[]
 # pp -> coefficients q_alpha = (1-y)^2 R.
 shifts=[(a,(-1)**sum(a)*math.prod(math.comb(2,v)for v in a))for a in itertools.product(range(3),repeat=4)]
 for a in sp:
  gr=defaultdict(int)
  for d,v in shifts:
   b=tuple(x-y for x,y in zip(a,d))
   if min(b)>=0 and sum(b)<=cap:gr[ki[tuple(sorted(b))]]+=v
  bb.append({j:v for j,v in gr.items()if v})
 rows=[]
 for h in (2,3):
  for put in range(h,L+1):
   for l in exactparts(h,put,1):
    for v in exactparts(4-h,L-put,0):
     co=defaultdict(int);pr=tuple(range(1,m+1) for m in l)
     for s in itertools.product(*pr):
      m=sum(s);a=tuple(sorted(tuple(x-y for x,y in zip(l,s))+v));w=(g//cat(m-1))*(2*m-3)*math.prod(cat(z-1) for z in s)
      co[pi[a]]+=w
     rows.append(co)
 if not keep_mod:
  R=[]
  for row in rows:
   rr=defaultdict(int)
   for i,v in row.items():
    for j,c in bb[i].items():rr[j]+=v*c
   gg=math.gcd(*rr.values()) if rr else 0
   if gg:R.append([rr.get(j,0)//gg for j in range(len(sh))])
  return sh,R
 def mat(rs,n):
  rr=[];cc=[];dd=[]
  for i,v in enumerate(rs):
   for j,z in v.items():rr.append(i);cc.append(j);dd.append(z%p)
  return csr_matrix((dd,(rr,cc)),shape=(len(rs),n),dtype=np.int64)
 a=(mat(rows,len(sp))@mat(bb,len(sh))).toarray()%p
 return sh,a
def rank(k,p=P):
 st=time.monotonic();sh,a=matrix(k,p);nr,n=a.shape
 i=0;ps=[]
 for j in list(range(1,n))+[0]:
  r=np.flatnonzero(a[i:,j])
  if not len(r):continue
  ir=i+int(r[0])
  if ir!=i:a[[ir,i]]=a[[i,ir]]
  a[i]=a[i]*pow(int(a[i,j]),-1,p)%p
  if i+1<nr:a[i+1:]=(a[i+1:]-a[i+1:,j,None]*a[i])%p
  i+=1;ps.append(j)
  if i==nr:break
 st='NO-fullminor' if i==n else ('mod-YES' if 0 not in ps else 'mod-NO-needs-rank-upper')
 print('deficit=2',k,2*k-2,nr,n,i,st,flush=True)
if __name__=='__main__':
 for k in map(int,sys.argv[1:]):rank(k)

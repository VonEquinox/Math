#!/usr/bin/env python3
"""Exact shared exterior arrays for q_out=6. No hypothesis of equal amplitude of the two exceptional covectors."""
import argparse,collections,json,glob
import numpy as np
from t11_h6_g6_lowfive_common_shape_py import native_rows,exact_forced,expose,verify_dual
def ep(i):return (int(i>=3),2+i%3)
def setup(A,r,high):
 T=r['T'];L=sorted(T);O=[j for j in range(30) if j not in L];c=r['groups'];P=[int(max(0,i-1)) for i in range(6)]
 X=[frozenset(i for f in u for i in ep(f)) for u in c]
 V=[(i,j) for i in range(5) for j in range(32) if not r['ext'][i]>>j&1]
 G=[];R=[];F=[]
 def vec(j,U):
  return tuple(int(A[j,f])*U.get(i,0) for i,f in V)
 for i in range(1,5):
  for j in O:G.append(vec(j,{0:-1,i:1 if i==1 else -1}))
 A0=set(G)
 for e,j in enumerate(T):
  for i in X[P[e]]:
   u=vec(j,{i:1})
   if any(u) and u not in A0:A0.add(u);G.append(u)
  for f,k in enumerate(T):
   if P[e]!=P[f] and r['owner'][f]==r['owner'][e]:
    for h in c[P[e]]:
     u=vec(k,{i:1 for i in ep(h)})
     if any(u) and u not in A0:A0.add(u);G.append(u)
 for e,j in enumerate(T):
  for i in range(5):
   if i not in X[P[e]]:
    R.append(['ext',e,i]);F.append(vec(j,{i:1}))
  for q,k in enumerate(T):
   if r['owner'][q]!=r['owner'][e]:
    for f in c[P[e]]:
     R.append(['root',e,q,f]);F.append(vec(k,{i:1 for i in ep(f)}))
 for j in high:
  R.append(['high',j]);F.append(vec(j,{0:1}))
 return V,np.array(G,dtype=np.int64),R,np.array(F,dtype=np.int64)
def key(x):return(x['m'],tuple(x['T']),tuple(x['D']),tuple(x['special']),tuple(x['mode']))
def one(A,r,saved):
 H=[j for j,q in r['H']]
 V,G,R,F=setup(A,r,H)
 # Exact early necessary rank gates ignore nonnegativity, so pass to the original cone.
 flags0=exact_forced(G,F)
 bad0=[k for k,b in zip(R,flags0) if b and k[0]!='high']
 if bad0:
  return dict(result='zeroLinearStress',forced=bad0)
 hi0=[k[1] for k,b in zip(R,flags0) if not b and k[0]=='high']
 if len(hi0)<5:return dict(result='linearHighQuota',high=hi0)
 W,Y=expose(G) if saved is None else (saved['allowed'],saved.get('dual'))
 R0=set(range(len(V)))-set(W);assert not R0 or Y and verify_dual(G,R0,Y)
 flags=flags0 if not R0 else exact_forced(G[:,W],F[:,W])
 p=[0]*5
 for i in W:
  a,f=V[i];p[a]|=1<<f
 hi=[k[1] for k,b in zip(R,flags) if not b and k[0]=='high']
 bad=[k for k,b in zip(R,flags) if b and k[0]!='high']
 Q=[sum(1<<f for f in range(32) if A[j,f]) for j in r['T']]
 holes=[]
 for i,j in enumerate(r['T']):
  u=0 if i<2 and not r['mode'][i] else r['U'][r['owner'][i]]
  for e in r['E'][i]:u|=p[e]
  if u!=(0xffffffff^Q[i]):holes.append(j)
 if any(not x for x in p):result='extZero'
 elif bad:result='zeroStress'
 elif holes:result='lowFacet'
 elif len(hi)<5:result='highQuota'
 else:result='open'
 return dict(result=result,allowed=W,dual=Y,P=p,high=hi,forced=bad,holes=holes)
def main():
 pa=argparse.ArgumentParser();pa.add_argument('raw');pa.add_argument('catalog')
 pa.add_argument('--cold');pa.add_argument('--reverse',action='store_true');pa.add_argument('--mod',type=int,default=1);pa.add_argument('--shard',type=int,default=0)
 a=pa.parse_args();A=native_rows(json.load(open(a.raw)));S=collections.Counter()
 def rd(pat):
  for f in sorted(glob.glob(pat)):
   for x in open(f):
    if x.endswith('\n'):
     q=json.loads(x)
     if q.get('sig'):yield q
 R={key(x):x for p in sorted(glob.glob(a.cold or 'EMPTY_COLD_REPLAY_PATTERN')) for x in map(json.loads,open(p)) if 'T' in x}
 D=list(rd(a.catalog)) if a.reverse else rd(a.catalog)
 for i,r in enumerate(D[::-1] if a.reverse else D):
  if i%a.mod!=a.shard:continue
  p=key(r);x=one(A,r,R.get(p));st={**{b:r[b] for b in ['m','T','D','special','mode']},**x}
  if a.cold:assert p in R and st==R[p]
  S[x['result']]+=1
  print(json.dumps(st,separators=(',',':')),flush=True)
 print(json.dumps(dict(summary=S)),flush=True)
if __name__=='__main__':main()

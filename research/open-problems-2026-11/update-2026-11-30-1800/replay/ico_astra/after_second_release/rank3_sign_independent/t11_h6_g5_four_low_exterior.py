#!/usr/bin/env python3
"""Necessary exact common five exterior array for g5 and four outside natives."""
import argparse,json,collections
import numpy as np
from t11_h6_g5_fixed_orthant_exact import native_rows,expose,verify_dual,exact_forced
def ep(i):return (int(i>=3),2+i%3)
def setup(A,r,high):
 T=r['T'];L=sorted(T);O=[j for j in range(30) if j not in L];cells=r['B']
 groups=[frozenset(i for k in u for i in ep(k)) for u in cells]
 line=[next(i for i,u in enumerate(r['actualLine']) if j in u) for j in range(4)]
 V=[(i,j) for i in range(5) for j in range(32) if not r['exposure'][i]>>j&1]
 G=[];R=[];F=[]
 def vec(j,U):
  return tuple(int(A[j,f])*U.get(i,0) for i,f in V)
 for i in range(1,5):
  for j in O:G.append(vec(j,{0:-1,i:1 if i==1 else -1}))
 G1=set(G)
 for e,j in enumerate(T):
  for i in groups[e]:
   y=vec(j,{i:1})
   if any(y) and y not in G1:G1.add(y);G.append(y)
  for f,k in enumerate(T):
   if f!=e and line[f]==line[e]:
    for h in cells[e]:
     y=vec(k,{i:1 for i in ep(h)})
     if any(y) and y not in G1:G1.add(y);G.append(y)
 for e,j in enumerate(T):
  for i in range(5):
   if i not in groups[e]:
    R.append(['ext',e,i]);F.append(vec(j,{i:1}))
  for f,k in enumerate(T):
   if line[e]!=line[f]:
    for h in cells[e]:
     R.append(['root',e,f,h]);F.append(vec(k,{i:1 for i in ep(h)}))
 for j in high:
  R.append(['high',j]);F.append(vec(j,{0:1}))
 return V,np.array(G,dtype=np.int64),R,np.array(F,dtype=np.int64)
def key(x):return(tuple(x['T']),tuple(tuple(y) for y in x['B']),tuple(x['D']),tuple(x['mode']))
def one(A,r,saved):
 high=[j for j,q in r['H']]
 V,G,R,F=setup(A,r,high)
 flags0=exact_forced(G,F)
 bad0=[k for k,s in zip(R,flags0) if s and k[0]!='high']
 if bad0:return dict(result='zeroLinearStress',forced=bad0)
 hi0=[q[1] for q,s in zip(R,flags0) if not s and q[0]=='high']
 if len(hi0)<7:return dict(result='linearHighQuota',high=hi0)
 v,y=expose(G) if saved is None else (saved['allowed'],saved.get('dual'))
 X=set(range(len(V)))-set(v)
 assert not X or y and verify_dual(G,X,y)
 f=exact_forced(G[:,v],F[:,v]) if X else flags0
 p=[0]*5
 for i in v:
  k,t=V[i];p[k]|=1<<t
 H=[k[1] for k,s in zip(R,f) if not s and k[0]=='high']
 bad=[k for k,s in zip(R,f) if s and k[0]!='high']
 holes=[]
 for i,j in enumerate(r['T']):
  u=r['U'][r['owner'][i]] if r['mode'][i] else 0
  for k in r['ext'][i]:u|=p[k]
  if u!=(0xffffffff^sum(1<<t for t in range(32) if A[j,t])):holes.append(j)
 s='extZero' if any(not q for q in p) else 'zeroStress' if bad else 'lowFacet' if holes else 'highQuota' if len(H)<7 else 'open'
 return dict(result=s,allowed=v,dual=y,P=p,high=H,forced=bad,holes=holes)
def main():
 p=argparse.ArgumentParser()
 p.add_argument('raw');p.add_argument('catalog');p.add_argument('--reverse',action='store_true');p.add_argument('--replay')
 p.add_argument('--shard',type=int,default=0);p.add_argument('--mod',type=int,default=1);a=p.parse_args()
 A=native_rows(json.load(open(a.raw)));T=[d for r in map(json.loads,open(a.catalog)) for d in r.get('rows',[])];D={key(x):x for x in map(json.loads,open(a.replay)) if 'T' in x} if a.replay else {};S=collections.Counter()
 for i,r in enumerate(T[::-1] if a.reverse else T):
  if i%a.mod!=a.shard:continue
  z=one(A,r,D.get(key(r)))
  u={**{j:r[j] for j in ['m','T','B','D','mode']},**z}
  if a.replay:assert u==D[key(r)]
  S[z['result']]+=1;print(json.dumps(u,separators=(',',':')),flush=True)
 print(json.dumps(dict(summary=S)),flush=True)
if __name__=='__main__': main()

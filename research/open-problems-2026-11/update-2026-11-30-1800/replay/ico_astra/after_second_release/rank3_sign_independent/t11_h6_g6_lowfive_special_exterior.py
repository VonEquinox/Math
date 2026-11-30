#!/usr/bin/env python3
"""Exact common normalized exterior shape restrictions in exceptional q_out=5."""
import argparse,collections,json
import numpy as np
from t11_h6_g6_lowfive_common_shape_py import native_rows,exact_forced,expose,verify_dual

def ep(i):return (int(i>=3),2+i%3)
def setup(A,r,high):
 T=r['T'];L=sorted(T);O=[j for j in range(30) if j not in L];cell=r['cellGroups']
 p=[frozenset(i for f in cg for i in ep(f)) for cg in cell]
 V=[(i,j) for i in range(5) for j in range(32) if not r['exposure'][i]>>j&1]
 G=[];R=[];F=[]
 def vec(j,U):
  return [int(A[j,f])*U.get(i,0) for i,f in V]
 for i in range(1,5):
  for j in O:G.append(vec(j,{0:-1,i:1 if i==1 else -1}))
 for t,j in enumerate(T):
  for i in p[t]:
   u=vec(j,{i:1})
   if any(u):G.append(u)
  for s,k in enumerate(T):
   if s!=t and r['owner'][s]==r['owner'][t]:
    for f in cell[t]:
     u=vec(k,{i:1 for i in ep(f)})
     if any(u):G.append(u)
 for e,j in enumerate(T):
  for i in range(5):
   if i not in p[e]:
    R.append(['ext',e,i]);F.append(vec(j,{i:1}))
  for q,k in enumerate(T):
   if r['owner'][q]!=r['owner'][e]:
    for f in cell[e]:
     R.append(['root',e,q,f]);F.append(vec(k,{i:1 for i in ep(f)}))
 for j in high:
  R.append(['high',j]);F.append(vec(j,{0:1}))
 return V,np.array(G,dtype=np.int64),R,np.array(F,dtype=np.int64)
def subkey(x):return (x['m'],tuple(x['T']),tuple(x['groups']),tuple(x['special']),x['rawH'],x['mode'])
def one(A,r,saved):
 H=[j for j,q in r['H']]
 V,G,R,F=setup(A,r,H)
 W,Y=expose(G) if saved is None else (saved['allowed'],saved.get('dual'))
 R0=set(range(len(V)))-set(W);assert not R0 or Y and verify_dual(G,R0,Y)
 flags=exact_forced(G[:,W],F[:,W])
 p=[0]*5
 for i in W:
  a,f=V[i];p[a]|=1<<f
 hi=[k[1] for k,b in zip(R,flags) if not b and k[0]=='high']
 bad=[k for k,b in zip(R,flags) if b and k[0]!='high']
 Q=[sum(1<<f for f in range(32) if A[j,f]) for j in r['T']]
 Y0=r['U'];holes=[]
 for i,j in enumerate(r['T']):
  u=0 if i==0 and r['mode']==0 else Y0[r['owner'][i]]
  for e in r['ext'][i]:u|=p[e]
  if u!=0xffffffff^Q[i]:holes.append(j)
 if any(not x for x in p):result='extZero'
 elif bad:result='zeroStress'
 elif holes:result='lowFacet'
 elif len(hi)<6:result='highQuota'
 else:result='open'
 return dict(result=result,allowed=W,dual=Y,P=p,high=hi,forced=bad,holes=holes)
def main():
 pa=argparse.ArgumentParser()
 pa.add_argument('raw');pa.add_argument('catalog');pa.add_argument('--reverse',action='store_true');pa.add_argument('--replay');pa.add_argument('--shard',type=int,default=0);pa.add_argument('--mod',type=int,default=1)
 a=pa.parse_args();A=native_rows(json.load(open(a.raw)))
 R={}
 if a.replay:R={subkey(r):r for r in map(json.loads,open(a.replay)) if 'T' in r}
 def jl(p):
  for row in open(p):
   if row.endswith('\n') and row.startswith('{'):
    r=json.loads(row)
    if 'T' in r:yield r
 E=list(jl(a.catalog)) if a.reverse else jl(a.catalog)
 st=collections.Counter()
 for k,r in enumerate(E[::-1] if a.reverse else E):
  if k%a.mod!=a.shard:continue
  q=subkey(r)
  P=[i for i in r['owner'] if i>=0]
  if len(P)-len(set(P))>1:st['twoReuseAnalytic']+=1;continue
  if a.replay and q not in R:continue
  x=one(A,r,R.get(q))
  if q in R:assert R[q]=={**{b:r[b] for b in ['m','T','groups','special','rawH','mode']},**x}
  st[x['result']]+=1
  print(json.dumps({**{b:r[b] for b in ['m','T','groups','special','rawH','mode']},**x},separators=(',',':')),flush=True)
 print(json.dumps(dict(summary=st)),flush=True)
if __name__=='__main__':main()

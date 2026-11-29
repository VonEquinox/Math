"""CPU-only integer verification, no LP. Build all qualifying outer masks by *ordinary S6* orbits, independently of the solver's augmented S7 construction."""
from pathlib import Path
from itertools import combinations_with_replacement as cw,permutations
from collections import Counter
import sys,json,numpy as np
p=Path(__file__).resolve().parent;src=Path(sys.argv[1]);case=int(sys.argv[2])if len(sys.argv)>2 else None
def mask(d,t):
 v=[0]*64
 for i in range(1,64):v[i]=v[i&(i-1)]+t[(i&-i).bit_length()-1]
 return sum(1<<(i-1)for i in range(1,64)if v[i]==d)
V=[10 if min(i.bit_count(),7-i.bit_count())==1 else 2 if min(i.bit_count(),7-i.bit_count())==2 else 1 for i in range(1,64)];M=set()
for l in src.read_text().splitlines():
 d,*t,z=map(int,l.split());assert mask(d,t)==z
 if sum(v*((z>>i)&1)for i,v in enumerate(V))<37:continue
 for a in set(permutations(t)):M.add(mask(d,a))
assert len(M)==5362;E=np.array([[(m>>j)&1 for j in range(63)]for m in sorted(M)],dtype=np.int64)
C=sorted((tuple(1-v.count(j)for j in range(7))for v in cw(range(7),5)),reverse=True);W=[mask(1,c)for c in C];D=json.loads((p/'period49-native-sources.json').read_text());assert len(D)==25
scale=1000000;bb=np.full(63,7,np.int64);bb[2]=14;cnts=Counter()
def rec(lo,up,act,tree):
 op=tree[0];cnts[op]+=1;assert len(act) and all(lo<=up)
 if op=='class':
  h=tree[1];assert 0<h<len(act);rec(lo,up,act[:h],tree[2]);rec(lo,up,act[h:],tree[3]);return
 if op=='split':
  _,j,h,t1,t2=tree;assert 0<=j<len(up)and lo[j]<=h<up[j];v=up.copy();v[j]=h;rec(lo,v,act,t1);v=lo.copy();v[j]=h+1;rec(v,up,act,t2);return
 need=A@lo-bb
 if sum(up)==18:need=np.maximum(need,A@up-bb)
 if op=='raw':
  assert sum(lo)>18 or sum(up)<18 or max(need)>1;return
 if op=='rawfilter':nxt=act[np.all(E[act][:,need>0]!=0,axis=1)];assert len(nxt)<len(act)
 else:
  assert op=='price'or op=='tight';y=np.zeros(63,np.int64)
  for j,v in tree[1]:assert 0<=j<63 and type(v)==int and 0<v<10**10 and y[j]==0;y[j]=v
  # Every dot product < 63*10^10*49+63*10^10*14 < 2^63, all integer quantities are exact.
  r=scale-A.T@y;sl=bb@y+np.minimum(r,0)@lo+np.maximum(r,0)@up+E[act]@y-18*scale
  if op=='price':nxt=act[sl>=0];assert len(nxt)<len(act)
  else:
   assert min(sl)>=0;delta=int(max(sl));v=lo.copy();u=up.copy()
   for j,k in enumerate(r):
    if k>0:v[j]=max(lo[j],up[j]-delta//int(k))
    if k<0:u[j]=min(up[j],lo[j]+delta//int(-k))
   assert np.any(v!=lo)or np.any(u!=up);rec(v,u,act,tree[2]);return
 if len(nxt):rec(lo,up,nxt,tree[-1])
 else:assert tree[-1]==0
for g,deck in enumerate(D):
 if case is not None and case!=g:continue
 cc=Counter(deck);ix=sorted(cc);up=np.array([cc[j]for j in ix]);A=np.array([[(W[i]>>j)&1 for i in ix]for j in range(63)],np.int64);assert all(A@up==20);tree=json.loads((p/'external_forest'/f'{g}.json').read_text());rec(np.zeros(len(ix),np.int64),up,np.arange(5362),tree)
print('PASS',case if case is not None else 'ALL 25 marked templates','native S6 generated 5362 true masks (loss <=23); exact projected integer tree',cnts,'nodes',sum(cnts.values()))

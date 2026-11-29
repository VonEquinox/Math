"""Actual complete 2x4 ordinary saturation templates restricted to q16.
Does not cover one unused short shape; that separate branch is next."""
from pathlib import Path
from functools import lru_cache
from collections import Counter
import json
P=Path(__file__).resolve().parent
D=json.loads((P/'t11_821_n19_metadata.json').read_text());R=D['R'];V=D['RT'];L=D['L'];U=D['H'];FF={int(d):t for d,t in D['F'].items()}
def ors(x):
 a=0
 for i in x:a|=i
 return a
UU=[tuple(ors(t for t,z,m in I if t&h==t)for h in U)for I in V]
CC=[ors(m for t,z,m in I)for I in V];MM=[ors(z for t,z,m in I)for I in V]
@lru_cache(None)
def tri(f):
 return tuple(d for d in FF if not d&f)
@lru_cache(None)
def witness(q,options):
 return any(t&q==t for t in options)
O=[];C=Counter()
Q=(P/'t11_pair_grid24_sat8_all_candidates.dat').open()
for l in Q:
 f,*A=map(int,l.split());C['ordinary']+=1
 a=tuple(zip(A[::2],A[1::2]))
 b=tuple(sorted((j,i)for i,j in a))
 if a>b:continue
 C['original-slot orientations after swap']+=1
 if any(not V[i]for i in A):continue
 C['all 8 theta chart compatible']+=1
 if not all(ors(UU[i][j]for i in A)&L[j]==L[j] for j in range(30)if f>>j&1):
  continue
 C['theta necessary eight receivers']+=1
 G=[(1<<32)-1]*2
 for i,j in a:G[0]&=R[i];G[1]&=R[j];G.append(R[i]&R[j])
 m=ors(MM[i]for i in A);u=ors(CC[i]for i in A)
 for d in tri(f):
  x,y,k,q=FF[d]
  if (m|q).bit_count()<8:continue
  C['q16 marker upper & disjoint']+=1
  x,y=tuple(x),tuple(y)
  if not ((all(witness(q0,x)for q0 in G[:2])and all(witness(q0,y)for q0 in G[2:]))or (all(witness(q0,y)for q0 in G[:2])and all(witness(q0,x)for q0 in G[2:]))):
   continue
  C['exact raw triangle sign witnesses']+=1
  O.append((d,f,list(A),u|k,m|q))
print('physical q16 t11 (8,2,1) N19 all-live short branch gates',dict(C),flush=True)
(P/'t11_821_n19_live_metadata.json').write_text(json.dumps(O,separators=(',',':'))+'\n')

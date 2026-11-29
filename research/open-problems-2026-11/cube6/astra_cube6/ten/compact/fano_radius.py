"""Check all 30 labelled Fano plane designs; identify the two globally furthest ternary syndromes and the local parity checks."""
from build_table import *
from pathlib import Path
from collections import Counter
import numpy as np
D=3**15;ds=np.memmap(sys.argv[1],dtype='u1',mode='r',shape=(3,D));dd=ds.min(axis=0);assert dd.max()==12
h=frozenset(sum(1<<(v-1)for v in (i,j,i^j))for i in range(1,8)for j in range(i+1,8)if j<i^j)
allf={}
for p in itertools.permutations(range(7)):
 v=frozenset(sum(1<<p[i]for i in range(7)if u>>i&1)for u in h)
 par=sum(p[i]>p[j]for i in range(7)for j in range(i+1,7))%2
 assert v not in allf or allf[v]==par;allf[v]=par
assert len(allf)==30
cls=[set(),set()];neg=[]
for f,p in allf.items():
 v=sy([int(u in f)for u in U]);cls[p].add(v);neg.append(idx(plus(v,v)))
assert sorted(map(len,cls))==[1,1] and set(neg)==set(np.where(dd==12)[0])
x,y=[next(iter(s))for s in cls];assert plus(x,y)==sy([1]*35)
print('all 30 labelled Fano planes give two classes indexed by permutation parity; their negatives exactly all norm-12 classes;',sorted(set(neg)))
print('full-residue distances',[[int(ds[i,z])for i in range(3)]for z in sorted(set(neg))])
rows=[]
for k in range(7):
 v=[i for i in range(7)if i!=k];seen=set()
 for p in itertools.permutations(v):
  pairs=tuple(sorted(tuple(sorted(p[j:j+2]))for j in (0,2,4)))
  if pairs in seen:continue
  seen.add(pairs)
  rr=[]
  for u in U:
   if all(sum((u>>i)&1 for i in v)==1 for v in pairs):rr.append((-1)**sum((u>>v[1])&1 for v in pairs)%3)
   else:rr.append(0)
  rows.append(rr)
assert len(rows)==105
rows5=[[int((u&sm)==u)for u in U]for sm in range(128)if sm.bit_count()==5]
def rank(m):
 M=[r.copy()for r in m];j=0
 for i in range(35):
  k=next((k for k in range(j,len(M))if M[k][i]%3),None)
  if k is None:continue
  M[j],M[k]=M[k],M[j];M[j]=[(pow(M[j][i],-1,3)*x)%3 for x in M[j]]
  for k in range(j+1,len(M)):
   if M[k][i]:a=M[k][i];M[k]=[(v-a*w)%3 for v,w in zip(M[k],M[j])]
  j+=1
 return j
for row in rows+rows5:assert all(sum(a for u,a in zip(U,row)if e&u==e)%3==0 for e in E)
assert rank(rows)==14 and rank(rows+rows5[:1])==15
print('elementary local checks supplying whole dual: 105 signed eight-triple pair trades span rank14, plus ANY one complete five-set (sum10=1 mod3).')

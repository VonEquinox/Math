"""Classify the two all-odd parity codes and the mandatory-point-compatible 48-planes."""
from itertools import combinations,permutations
from collections import Counter,defaultdict
from functools import reduce
from operator import xor
from pathlib import Path
import sys
D=(0,1,2,3) if int(sys.argv[1])==0 else (0,1,2,4); lab=[i for i in range(16) if i not in D];dct={v:i for i,v in enumerate(lab)}
C=[w for w in range(4096) if w.bit_count()%2==0 and reduce(xor,(a for i,a in enumerate(lab) if w>>i&1),0)==0]
def xorarr(base):
 out=[0]
 for b in base:out += [a^b for a in out]
 return out
def basis(iterable):
 bs=[];span={0};idx=[]
 for j,a in enumerate(iterable):
  if a not in span:
   bs.append(a);idx.append(j);span|={s^a for s in span}
 return bs,idx
base,_=basis(C); assert len(base)==7
words=xorarr(base); lam=[sum((w>>i&1)<<j for j,w in enumerate(base)) for i in range(12)];lbase,lix=basis(lam);src=xorarr(lbase); H=[[p for p,w in enumerate(words) if w.bit_count()==4 and w>>i&1] for i in range(12)];autom=[]
for T in permutations(range(1,16),4):
 lin=xorarr(T)
 if len(set(lin))<16: continue
 for a in D:
  if set(lin[i]^a for i in D)!=set(D):continue
  perm=[dct[lin[i]^a] for i in lab]; dst=xorarr([lam[perm[i]] for i in lix]);P=[0]*128
  for x,y in zip(src,dst):P[x]=y
  assert all(P[x]==lam[perm[i]] for i,x in enumerate(lam));autom.append(P)
def canontrans(S):
 return min(tuple(sorted(a^t for a in S)) for t in S)
T0={}
for r,l in enumerate(lam):
 for a,b in combinations(range(1,128),2):
  c=a^b^l
  if c<=b or len(set(xorarr((a,b,c))))!=8:continue
  S=(0,a,b,c)
  if canontrans(S)!=S:continue
  good=[j for j,z in enumerate(S) if all(sum((-1)**((q&v).bit_count()%2) for v in S)-2*(-1)**((q&z).bit_count()%2)==0 for q in H[r])]
  if good:T0[S]=(r,good)
seen=set(); seeds=[]
for S in sorted(T0):
 if S in seen:continue
 seeds.append(S)
 for P in autom:
  SS=canontrans([P[i] for i in S]); assert SS in T0;seen.add(SS)
print(D,'w4',sum(x.bit_count()==4 for x in words),'order',len(autom),'allowed per row',Counter(r for r,g in T0.values()),'seed orbits',len(seeds),flush=True)
out=Path(f'astra_clifton4/n7_parity_{sys.argv[1]}.txt')
with out.open('w') as f:
 print(*lam,file=f)
 for rr in H:print(len(rr),*rr,file=f)
 print(len(T0),file=f)
 for t,(r,g) in T0.items():print(*t,r,*[int(j in g) for j in range(4)],file=f)
 print(len(seeds),file=f)
 for s in seeds:print(*s,file=f)
 print(len(autom),file=f)
 for k in autom: print(*k,file=f)

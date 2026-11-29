from pathlib import Path
from collections import defaultdict,Counter
from functools import lru_cache
import sys
from itertools import combinations
K=int(sys.argv[1]);M=int(sys.argv[2]);E0=int(sys.argv[3])
V=[min(x.bit_count(),6-x.bit_count()) for x in range(1,32)]
cols={}
for l in open('max5.tsv'):
 d,*v,m=map(int,l.split());s=tuple(sum((m>>i)&1 for i,z in enumerate(V) if z==j) for j in (1,2,3));cols[s]=1
cut=(2,8,6);cols=sorted([s for s in cols if s!=cut],key=lambda a:(-sum(a),a))
d=tuple(z*K-E0*c for z,c in zip((6,15,10),cut));H=M-E0;minmax=[{} for j in range(H+1)]
# Enumerate all feasible count vectors (noncut types); prune by simultaneously supporting weights.
weights=[(i,j,l) for i in range(6) for j in range(6) for l in range(6) if (i or j or l)]
def dot(v,w):return sum(a*b for a,b in zip(v,w))
up=[[max(dot(x,w) for x in cols[i:]) for w in weights] for i in range(len(cols))]
out=[]
def go(i,n,dd,t):
 if not n:
  if max(dd)<=0:out.append(t+(0,)*(len(cols)-i))
  return
 if i==len(cols):return
 if any(n*capacity<dot(dd,w) for capacity,w in zip(up[i],weights)):return
 cc=cols[i]
 for j in range(n+1):go(i+1,n-j,tuple(a-j*b for a,b in zip(dd,cc)),t+(j,))
go(0,H,d,())
print(K,M,E0,len(out))
if out:
 print([(c,min(v[j] for v in out),max(v[j] for v in out)) for j,c in enumerate(cols) if any(v[j] for v in out)])
 Path(f'sig5-{K}-{M}-{E0}.json').write_text(__import__('json').dumps({'types':cols,'options':out},separators=(',',':')))

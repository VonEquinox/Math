"""Two independent native evaluations and sensitivity controls for the physical 26-fold certificate. Pure standard library; no stored hit counts used to derive results."""
from itertools import combinations,product
from collections import Counter
from pathlib import Path
import json,hashlib,sys
p=Path(__file__).resolve().parent
def checked(raw,k=26,m=63):
 if len(raw)!=m or any(len(c)!=7 or sum(c)!=2 or any(type(x)is not int for x in c)for c in raw):return None
 # Route A: direct six-axis signed-dot equations on all 64 binary vertices.
 a={sum(b<<j for j,b in enumerate(x)):sum(sum(ci*xi for ci,xi in zip(c[:6],x))==1 for c in raw)for x in product((0,1),repeat=6)}
 # Route B: projectively invariant zero of weighted plus/minus signs. Re-evaluate all seven choices of affine chart root.
 for r in range(7):
  J=[j for j in range(7)if j!=r];z={}
  for w in range(7):
   for A in combinations(J,w):
    s=sum(1<<j for j in A);v=s if s<64 else s^127
    z[v]=sum(sum(c[j]*(-1 if j in A else 1)for j in range(7))==0 for c in raw)
  if z!=a:return None
 if a[0] or a[3]!=2 or min(a[i]for i in a if i not in(0,3))<k:return None
 return a
files=sorted(p.glob('FREE_k26_63_case*.json'));assert [f.name for f in files]==['FREE_k26_63_case37.json','FREE_k26_63_case38.json']
for f in files:
 z=json.loads(f.read_text());R=z['rows'];h=checked(R);assert h and [h[i]for i in range(64)]==z['hits'];print('PASS',f.name,hashlib.sha256(f.read_bytes()).hexdigest(),'raw distinct',len(set(tuple(c)for c in R)),'histogram',dict(sorted(Counter(h[s]for s in range(1,64)if s!=3).items())),'extra points',[(s,h[s]-26)for s in range(1,64)if s!=3 and h[s]>26],flush=True)
 # Alter one whole true sheet to a different genuine sheet with sum2, preserving file length and normalization. Find corruption real coverage rejects (rather than comparing saved hashes).
 rejected=next(((i,j)for i in range(len(R))for j in range(len(R))if R[i]!=R[j] and any(h[s]+int(sum(R[j][a]for a in range(6)if s>>a&1)==1)-int(sum(R[i][a]for a in range(6)if s>>a&1)==1)<26 for s in range(1,64)if s!=3)),None);assert rejected is not None;i,j=rejected;bad=R.copy();bad[i]=R[j];assert checked(bad)is None;assert checked(R,27)is None;print('PASS rejects altered legal row',i,'->',j,'and demands artificially raised 26->27.')

 tight={a for a in range(1,64)if a!=3 and h[a]==26};assert all(any(sum(c[j]for j in range(6)if a>>j&1)==1 for a in tight)for c in R);print('PASS deleting any one of all 63 physical rows drops a required point below 26.')

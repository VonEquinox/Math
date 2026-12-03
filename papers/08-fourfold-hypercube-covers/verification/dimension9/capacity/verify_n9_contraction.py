import sys
"""Independently replay the b>=8 contraction exclusion, integer arithmetic only."""
from pathlib import Path
from math import comb
import json
D=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).resolve().parent
p={}
for l in (D/'n9_contraction_profiles.txt').read_text().splitlines():
 g,t,*h=map(int,l.split());p.setdefault((g,t),set()).add(tuple(h))
# Complete local catalogue includes the omitted cut: normalize c=(1,1,0,...,0).
for z in range(1,256):
 t=z.bit_count()+(z.bit_count()%2)
 h=[[0]*4 for _ in range(2)]
 for x in range(1,256):
  if ((x&3).bit_count()==1):
   h[(x&z).bit_count()%2][min(x.bit_count(),9-x.bit_count())-1]+=1
 for g in range(2):p[g,t].add(tuple(h[g]))
def C(n,k):return comb(n,k) if 0<=k<=n else 0
d=json.loads((D/'n9_contraction_certificate_8.json').read_text())
W=d['W'];grid=d['grid'];Us=[]
for g in (0,1):
 scores=[]
 for s in (4,6,8,10):
  a={int(j):v for j,v in d['local'][f'{g} {s}'].items()}; assert all(min(v)>=0 for v in a.values())
  score=0
  for j,v in a.items():
   nj=C(s,j)*C(10-s,2-j);T=s-2*(j==2)
   score+=2*nj*max(sum(i*k for i,k in zip(v,h)) for h in p[g,T])
  # Use all nonzero *oriented* proper subsets as a separate check. Thus
  # there is no divide-by-two for level 5 and both complementary types occur.
  for k in range(1,10):
   for t in range(k+1):
    if t%2!=g:continue
    cnt=C(s,t)*C(10-s,k-t)
    if not cnt:continue
    qual=0
    for j,v in a.items():
     ic=C(t,j)*C(k-t,2-j);oc=C(s-t,j)*C(10-s-k+t,2-j)
     if ic:qual+=ic*v[min(k-1,10-k)-1]
     if oc:qual+=oc*v[min(k,9-k)-1]
    score+=cnt*max(0,W[min(k,10-k)-1]*grid-qual)
  scores.append(score)
 Us.append(max(scores))
demand=4*grid*sum(comb(10,k)*W[min(k,10-k)-1]for k in range(1,10))
assert Us==d['U']==[8120940,13420016]
assert demand==d['demand']==147048000
assert 8*Us[0]+6*Us[1]==d['cap']==145487616<demand and Us[0]<Us[1]
print("9D / 45 pair contractions / restored local cuts:",Us,demand,"b>=8 excluded; PASS")

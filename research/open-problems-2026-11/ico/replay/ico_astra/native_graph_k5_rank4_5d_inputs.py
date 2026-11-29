"""True 5D nine-source/either shore reduction for the UNIQUE ordinary rank4 residual, no symmetry of the factors. Build all actual angular configurations (do not merge them on their positive circuits alone)."""
from pathlib import Path
from itertools import combinations
from collections import Counter
import json
from residual_screen import *
from folded_nine_types import ttypes,canonical,cn
p=Path(__file__).resolve().parent;t=p/'nativeGraph';S=[[tuple(x)for x in r]for r in json.load((t/'K5rank4_poly.json').open())['matrix']];G=t/'K5rank4ang.dat';D=t/'K5rank4geom.dat';data=[]
with G.open('w')as f:
 for z in range(9):
  for m in range(2,10-z):
   for q in ttypes(9-z,m):
    if not canonical(q):continue
    C=cn(z,q);N=len(C)
    if N<20 or len({k for w in C for k in range(9)if w>>k&1})<9:continue
    i=len(data);data.append((i,m,z,N,tuple(C)));print(i,2,m,z,''.join(chr(97+a)+chr(97+b)for a,b in q),N,*C,file=f)
print('actual source angular configurations >=20 and all slots usable',len(data),'N histogram',dict(sorted(Counter(v[3]for v in data).items())),flush=True)
def ker_triple(q):return [mul(((-1)**j,0),dot(*(lambda r:(r[0],cross(r[1],r[2])))([v[:j]+v[j+1:]for v in q])))for j in range(4)]
with D.open('w')as f:
 for side,B in enumerate([S,list(zip(*S))]):
  m=len(B);n=len(B[0]);bs=[]
  for i,r in enumerate(B):
   if not bs or matrix_rank([B[s]for s in bs+[i]])>len(bs):bs.append(i)
   if len(bs)==4:break
  pts=[tuple(B[s][j]for s in bs)for j in range(n)];cols=[sum(1<<i for i,r in enumerate(B)if r[j]==O)for j in range(n)];st=set(cols)|{0}
  for u in cols:st|={s&u for s in list(st)}
  assert len(st)==83;print(m,n,n,len(st),file=f);print(*cols,file=f);print(*range(n),file=f);print(*sorted(st),file=f)
  for i,j,k in combinations(range(n),3):
   v=ker_triple([pts[i],pts[j],pts[k]]);assert any(v0!=O for v0 in v);mask=sum(1<<z for z,u in enumerate(pts)if dot(u,v)==O);print(i,j,k,mask,file=f)
  bad=[]
  for a,r in enumerate(B):
   for b,s in enumerate(B[:a]):
    for j,q in enumerate(r):
     for k,z in enumerate(s):
      if sign(sub(mul(q,z),mul(r[k],s[j])))>0:bad.append((a,j,b,k))
  print(len(bad),file=f)
  for v in bad:print(*v,file=f)
  print('proper facet-face lattice P/P*',side,n,m,'rank4 exact, every face including interior',len(st),'actual strict 2x2 conflicts',len(bad),flush=True)
s=(p/'folded_nine_propagation.cpp').read_text().replace('danger[19][19][25]','danger[32][32][32]').replace('forced[20][9]','forced[32][9]').replace('dom[20]','dom[32]').replace('own[25][20]','own[32][32]').replace('q+20','q+32');(p/'native_graph_k5_rank4_nine5.cpp').write_text(s)

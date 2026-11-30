"""Literal native geometric paired chords for one transverse big, m=1."""
from pathlib import Path
from functools import lru_cache
from collections import Counter,defaultdict
p=Path(__file__).resolve().parent
q=(p/'one_big_physical_copflow.py').read_text().split('\nP5=set()',1)[0]
D0={'__file__':str(p/'one_big_physical_copflow.py')}
exec(q,D0);globals().update({k:D0[k] for k in ('D','K','AT','zero','add','sub','mul','d','dot','cross','V','combinations')})
def sign(a):
 u,v=a;x=2*u+v;y=v
 if not y:return (x>0)-(x<0)
 if not x:return (y>0)-(y<0)
 if (x>0)==(y>0):return (x>0)-(x<0)
 if x*x>5*y*y:return (x>0)-(x<0)
 assert x*x!=5*y*y
 return (y>0)-(y<0)
@lru_cache(None)
def angle(i,j,k):
 return cross(d(V[j],V[i]),d(V[k],V[i]))
@lru_cache(None)
def paircode(e0,e1):
 if set(e0).intersection(e1):return 0
 a,b=e0;c,d0=e1
 r=angle(a,b,c);i=next(i for i,x in enumerate(r)if x!=zero)
 if angle(a,b,d0)[i]==zero or dot(r,d(V[d0],V[a]))!=zero:return 0
 far=sign(r[i])*sign(angle(a,b,d0)[i])<0
 rev=sign(angle(c,d0,a)[i])*sign(angle(c,d0,b)[i])<0
 return 1 if far and rev else 2

def reach(j,x):
 Y=1<<j;old=0
 while Y!=old:
  old=Y
  for a,b in x:
   k=(1<<a)|(1<<b)
   if k&Y:Y|=k
 return Y
@lru_cache(None)
def flow(e):
 G=[K[j]for j in e];components=set();cuts=set()
 for i in range(6):components.add(reach(i,G))
 for k,(a,b) in enumerate(G):
  r=reach(a,G[:k]+G[k+1:])
  if r>>b&1==0:cuts.add(r)
 return frozenset(components),frozenset(cuts)
@lru_cache(None)
def coflow0(c,s):
 # 6-column 0/1 integer rank; 1009 exceeds Hadamard maximum minor.
 B={}
 def update(v,ins):
  a=[int(v>>i&1)for i in range(6)]
  for i,x in enumerate(a):
   if x==0:continue
   if i not in B:
    if ins:B[i]=[(t*pow(x,-1,1009))%1009 for t in a]
    return False
   a[i:]=[(x1-x*y)%1009 for y,x1 in zip(B[i][i:],a[i:])]
  return True
 for v in c:update(v,True)
 return not any(update(v,False)for v in s)
def coflow(*sets):
 c,s=set(),set()
 for e in sets:
  a,b=flow(e);c.update(a);s.update(b)
 return coflow0(frozenset(c),frozenset(s))
F={tuple(sorted(f))for f in D['facets']if len(f)==5}
pairs=tuple(combinations(range(30),2))
Sq={}
for E,Z,M in AT:
 w=min(q[-1]for q in M)
 H=defaultdict(dict)
 for j,(a,b) in enumerate(E):H[a][b]=j;H[b][a]=j
 for uv in combinations(sorted(H),2):
  for op in combinations(sorted(set(H[uv[0]])&set(H[uv[1]])),2):
   if tuple(uv)>tuple(op):continue
   p0=tuple(H[x][y]for x in uv for y in op);deg=Counter(x for j in p0 for x in K[j])
   assert sorted(deg.values())==[1,1,2,2,2]
   tip={x for x,c in deg.items()if c==1}
   for same,other in ((uv,op),(op,uv)):
    a,b=same;r,s=other
    Q=tuple(sorted(tuple(sorted((H[a][v],H[b][v])))for v in (r,s)))
    for v in (a,b):
     for j in H[v].values():
      if set(K[j])!=tip:continue
      J=tuple(sorted((*p0,j)));assert J in F
      Sq.setdefault((J,Q),set()).add(w)
total=Counter();E0=[];geom=Counter()
for (J,(R,S)),width in sorted(Sq.items()):
 U=set(J);L=[q for q in pairs if q[0] not in U and q[1] not in U]
 A=[p for p in L if paircode(R,p)==2]
 B=[p for p in L if paircode(S,p)==2]
 geom[len(A),len(B)]+=1
 for a in A:
  for b in B:
   if set(a).intersection(b):continue
   total['two chord sets']+=1
   if not coflow(a,b):continue
   total['two common flows']+=1
   T=U|set(a)|set(b)
   for c in L:
    if set(c)&T or not coflow(a,b,c):continue
    total['three common flows']+=1
    E0.append((J,R,S,a,b,c,tuple(sorted(width))))
print('saturated pentagon rooted physical chord pairs',len(Sq),'chord candidate counts',dict(geom),flush=True)
print('concurrent m1 chord + coflow spectrum',dict(total),flush=True)
import json
(p/'concurrent_m1_chords_remaining.json').write_text(json.dumps(E0)+'\n')

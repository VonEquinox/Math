"""Exact H4 Minkowski counterexample in ordinary Euclidean coordinates nominally independent of any Cartan/wall-rank computation.
Construct the standard 600-cell, dual 120-cell, edge-midpoint rectification, and a nonhomothetic difference body.
All arithmetic before the final harmless positive scaling is integral in Z[phi]."""
from itertools import combinations,product,permutations
from collections import defaultdict,Counter
from pathlib import Path
import sys,json
Z=(0,0);U=(1,0);ph=(0,1);ta=(-1,1)
def plus(x,y):return x[0]+y[0],x[1]+y[1]
def sub(x,y):return x[0]-y[0],x[1]-y[1]
def mul(x,y):return x[0]*y[0]+x[1]*y[1],x[0]*y[1]+x[1]*y[0]+x[1]*y[1]
def neg(x):return -x[0],-x[1]
def con(x):return x[0]+x[1],-x[1]
def sign(x):
 a,b=x;u=2*a+b
 if not u or not b or (u>0)==(b>0):v=u+b
 else:v=(u*u-5*b*b)*(1 if u>0 else -1)
 return (v>0)-(v<0)
def add4(a,b):return tuple(map(plus,a,b))
def sub4(a,b):return tuple(map(sub,a,b))
def fac(t,a):return tuple(mul(t,v)for v in a)
def dp(x,y):
 u=v=0
 for (a,b),(c,d)in zip(x,y):
  q=b*d;u+=a*c+q;v+=a*d+b*c+q
 return u,v
def maxq(x):
 h=x[0]
 for q in x[1:]:
  if sign(sub(q,h))>0:h=q
 return h
def sum4(q):
 v=(Z,)*4
 for r in q:v=add4(v,r)
 return v
def model():
 S=set()
 for i in range(4):
  for v in ((2,0),(-2,0)):S.add(tuple(v if j==i else Z for j in range(4)))
 for t in product(((-1,0),U),repeat=4):S.add(t)
 for per in permutations(range(4)):
  if sum(per[i]>per[j]for i,j in combinations(range(4),2))%2:continue
  for a,b,c in product((-1,1),repeat=3):
   v=(Z,(a,0),(0,b),(-c,c));S.add(tuple(v[j]for j in per))
 S=sorted(S);assert len(S)==120 and all(dp(v,v)==(4,0)for v in S)
 # All tetrahedral facets of the 600-cell are the 4-cliques of its nearest-neighbor graph.
 adj=[{j for j,u in enumerate(S)if dp(v,u)==(0,2)}for v in S];assert all(len(e)==12 for e in adj)
 h=Counter();T=[]
 for i,a in enumerate(adj):
  for j in a:
   if i>=j:continue
   for k in a&adj[j]:
    if j>=k:continue
    for l in a&adj[j]&adj[k]:
     if k<l:T.append((i,j,k,l))
 assert len(T)==600;T.sort();D=[sum4(S[i]for i in q)for q in T];assert len(set(D))==600
 Hquad=None
 for i,n in enumerate(D):
  x=[dp(n,v)for v in S];h=maxq(x);assert all((z==h)==(j in T[i])for j,z in enumerate(x))
  if Hquad is None:Hquad=h
  else:assert Hquad==h
 print('600-cell 120 explicit vertices, 720 edges, 600 supporting regular tetrahedra (all 72000 signs); dual D has 600 vertices.',flush=True)
 # Dual edges of D: 120-cell vertices corresponding to adjacent tetrahedral facets.
 three=defaultdict(list)
 for i,q in enumerate(T):
  for f in combinations(q,3):three[f].append(i)
 assert len(three)==1200 and all(len(g)==2 for g in three.values());E=sorted(tuple(g)for g in three.values());ids={e:i for i,e in enumerate(E)};stars=[[]for _ in D];R=[add4(D[i],D[j])for i,j in E];assert len(set(R))==1200
 for i,(a,b)in enumerate(E):stars[a].append(i);stars[b].append(i)
 assert all(len(s)==4 for s in stars);N=[[]for v in R]
 for d,qs in enumerate(stars):
  for a,b in combinations(qs,2):N[a].append((b,d));N[b].append((a,d))
 assert all(len(t)==6 for t in N)
 # Five tetrahedra through any 600-cell edge, and a regular D pentagon whose rectification inherits frequency +/-1.
 t02=defaultdict(list)
 for i,face in enumerate(T):
  for q in combinations(face,2):t02[q].append(i)
 assert len(t02)==720 and all(len(q)==5 for q in t02.values())
 for q in t02.values():
  es=[x for x in combinations(sorted(q),2)if x in ids];assert len(es)==5 and all(sum(i in e for e in es)==2 for i in q)
 return S,D,R,T,E,N
def verify(wall=True):
 S,D,R,T,E,N=model();z=[con(v[0])for v in D];h=maxq(z);W=[plus(h,x)for x in z];s=plus(h,h);assert all(sign(x)>=0 and sign(sub(s,x))>=0 for x in W);assert set(W)!={h}
 n4=[tuple(map(con,v))for v in D];V=[None]*len(R);V[0]=(Z,)*4;st=[0];rankweight=Counter(W)
 while st:
  i=st.pop()
  for j,d in N[i]:
   p=add4(V[i],fac(W[d],sub4(R[j],R[i])))
   if V[j]is None:V[j]=p;st.append(j)
   else:assert V[j]==p
 assert all(x is not None for x in V);A=sorted(set(V));Ri={v:i for i,v in enumerate(R)};op=[Ri[tuple(map(neg,r))]for r in R];assert all(sub4(V[i],V[op[i]])==fac(s,r)for i,r in enumerate(R))
 print('rectified D has 1200 vertices and 3600 edges; 2400 triangular and 720 pentagonal 2-faces; scalar edge schedule',rankweight, 'unscaled A has',len(A),'distinct points, target scaling',s,flush=True)
 if wall:
  cnt=Counter()
  for n in S+D:
   hi=maxq([dp(n,r)for r in R]);f=[i for i,r in enumerate(R)if dp(n,r)==hi];cnt[len(f)]+=1;vals=[dp(n,r)for r in A];mx=maxq(vals);mn=neg(maxq([neg(x)for x in vals]));assert sub(mx,mn)==mul(hi,s)
  assert cnt=={4:600,30:120};print('exact width equality for all 720 R facet normals, 1200 target vertices attained as paired differences. Facet vertex sizes',cnt,flush=True)
 assert len(A)<len(R);print('VERIFIED strict nonhomothetic H4 rectified-120-cell difference body. Equalities integral; divide the displayed A point list by 2h for exact normalized factor.',flush=True)
 root=Path(__file__).resolve().parent;(root/'h4_compact_difference_points.json').write_text(json.dumps({'normalization_2h':s,'A':A},separators=(',',':'))+'\n')
if __name__=='__main__':verify()

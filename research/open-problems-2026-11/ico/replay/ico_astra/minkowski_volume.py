"""Exact volume of the smallest difference-body extremal shape and the regular P, via face fans over Q(phi)."""
from minkowski_conjugate import *
from construct_ico import fl
def volume(V):
 H={}
 for i,j,k in combinations(range(len(V)),3):
  n=cross(diff(V[j],V[i]),diff(V[k],V[i]));h=dot(n,V[i])
  if all(v==O for v in n):continue
  st=[sign(sub(h,dot(n,p)))for p in V]
  if min(st)<0 and max(st)>0:continue
  H[tuple(q for q,z in enumerate(st)if not z)]=1
 edges={tuple(sorted(set(f)&set(g)))for f,g in combinations(H,2)if len(set(f)&set(g))==2}
 def sm(q):
  v=O
  for x in q:v=add(v,x)
  return v
 cen=tuple(div(sm(v[i]for v in V),(len(V),0))for i in range(3));T=O
 for f in H:
  a=min(f);adj={i:[]for i in f}
  for i,j in edges:
   if i in adj and j in adj:adj[i].append(j);adj[j].append(i)
  assert all(len(x)==2 for x in adj.values());p=[a,min(adj[a])]
  while len(p)<len(f):p.append(next(j for j in adj[p[-1]]if j!=p[-2]))
  for i,j in zip(p[1:],p[2:]):
   v=dot(diff(V[a],cen),cross(diff(V[i],cen),diff(V[j],cen)))
   if sign(v)<0:v=neg(v)
   T=add(T,v)
 return div(T,(6,0))
if __name__=='__main__':
 f=json.loads((here/'minkowski_twenty_points.json').read_text());V=[tuple(tuple(map(Fr,z))for z in q)for q in f['V']];K=volume(V);P=volume(vs);R=div(K,P);print('exact volumes A, P, ratio',K,P,R,'approx',fl(R),flush=True)

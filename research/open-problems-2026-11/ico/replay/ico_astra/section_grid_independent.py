"""Independent pure Python, exact Gram determinant coplanarity (no C++ output input), all labeling permutations considered,
plus an optional stronger search for subsets forming 3x6 or 4x6 grids."""
from reflection_search import *
from itertools import combinations,product
from collections import defaultdict,Counter
def det(a,b,c,d,e,f):
 # determinant of symmetric 3x3 with upper triangle a,b,c,d,e,f
 return add(sub(mul(a,sub(mul(d,f),mul(e,e))),mul(b,sub(mul(b,f),mul(c,e)))),mul(c,sub(mul(b,e),mul(c,d))))
def main():
 E=list(combinations(range(30),2));ids={e:i for i,e in enumerate(E)};A=[0]*len(E);qu=set()
 for i,j,k,l in combinations(range(30),4):
  v,w,x=[diff(vs[a],vs[i])for a in (j,k,l)]
  if det(dot(v,v),dot(v,w),dot(v,x),dot(w,w),dot(w,x),dot(x,x))!=O:continue
  qu.add((i,j,k,l))
  for a,b,c,d in ((i,j,k,l),(i,k,j,l),(i,l,j,k)):
   u,h=ids[a,b],ids[c,d];A[u]|=1<<h;A[h]|=1<<u
 assert len(qu)==2235
 rows=defaultdict(list);cnts=[0,0]
 def clique(v,q):
  need=6-len(q)
  if need==0:
   cnts[0]+=1;edges=[E[p]for p in q];assert edges[0][0]==0
   for f in product((0,1),repeat=5):
    e2=[edges[0],*(v[::-1]if s else v for v,s in zip(edges[1:],f))];e2.sort();row=tuple(a for a,b in e2);b=tuple(b for a,b in e2);rows[row].append(b);cnts[1]+=1
   return
  while v.bit_count()>=need:
   bit=v&-v;v^=bit;p=bit.bit_length()-1;clique(v&A[p],q+[p])
 for j in range(1,30):
  e=ids[0,j];clique(A[e],[e])
 mx=0;sp=0;ad=0;hit=0;g=None
 for base,rest in rows.items():
  assert len(set(rest))==len(rest)
  if len(rest)<2:continue
  # adjacency between possible partner rows, then a 4-clique would complete 5 rows.
  D=[0]*len(rest);bits=[sum(1<<x for x in r)for r in rest]
  for i,j in combinations(range(len(rest)),2):
   if bits[i]&bits[j]:continue
   sp+=1
   if all(tuple(sorted((rest[i][a],rest[j][a],rest[i][b],rest[j][b])))in qu for a,b in combinations(range(6),2)):
    D[i]|=1<<j;D[j]|=1<<i;ad+=1
  if any(D):mx=max(mx,3)
  for i,h in enumerate(D):
   for j in range(i+1,len(rest)):
    if not h>>j&1:continue
    k=h&D[j]
    if k:mx=max(mx,4)
    if any(k>>t&1 and k&D[t]for t in range(len(rest))):hit+=1;g=(base,rest[i],rest[j]);break
 print('independent Q(phi) Gram tests: quads',len(qu),'six-match cliques and orientations',cnts,'starter sets',len(rows),'disjoint row-pair tests',sp,'valid pairs',ad,'5x6 witnesses',hit,'strongest observed 6-column rows',max(2,mx),flush=True);assert hit==0
if __name__=='__main__':main()

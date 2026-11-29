"""Exactly ten failed physical vertices consisting of two disjoint planar K-cyclic quadruples plus one antipodal pair; optional joint projected edge-pencils for the (2,4,4) case of three independent carrier normals and three doubled projective directions."""
from pathlib import Path
from itertools import combinations
from collections import Counter
from positive_orbits import G,vs
from construct_ico import neg
h=Path(__file__).resolve().parent
def main():
 rank=[int(x)for x in open('/tmp/ico_stress_rank32768.dat').read().split()];L=list(map(int,open('/tmp/ico_joint_stress.dat').readline().split()));mp={l:i//2 for i,l in enumerate(L)};rnk=lambda q:rank[sum(1<<i for i in {mp[j]for j in q})];cc={tuple(map(int,x.split()))for x in Path('/tmp/ico_grid.dat').read_text().splitlines()[1:]};Q=[q for q in sorted(cc)if all(rnk(set(q)-{v})==rnk(q)for v in q)];assert len(Q)==195
 edges={p:i for i,p in enumerate(combinations(range(30),2))};loc={}
 for l in Path('/tmp/ico_chords30.dat').read_text().splitlines()[1:]:
  a,b,k=map(int,l.split());loc[a,b]=loc[b,a]=k
 K={};allp={}
 for q in Q:
  a,b,c,d=q;xs={}
  for u,v in [((a,b),(c,d)),((a,c),(b,d)),((a,d),(b,c))]:
   e,f=edges[u],edges[v];t=loc[e,f]
   if t<0:xs[t]=(e,f)
  assert len(xs)==2;K[q]=xs
 opp={i:vs.index(tuple(neg(a)for a in v))for i,v in enumerate(vs)};Y=set();anchor=set();middles=Counter();massign=0
 for q,p in combinations(Q,2):
  b=set(q)|set(p)
  if len(b)!=8:continue
  common=K[q].keys()&K[p].keys();
  for i,j in opp.items():
   if i>=j or i in b or j in b:continue
   D=tuple(sorted(b|{i,j}));Y.add(D)
   if not common:continue
   ee=edges[i,j];points=(K[q]|K[p])
   # If any common axis exists, the light doubled direction is either that axis or one of the two squares' transverse axes; their union is sufficient.
   if any(loc.get((ee,u))==x==loc.get((ee,v))for x,(u,v)in points.items()):anchor.add(D);massign+=1
 def orbs(A):
  D=set(A);Z=[]
  while D:
   d=min(D);o={tuple(sorted(g[32+j]for j in d))for g in G};assert o<=D;D-=o;Z.append((d,len(o),int(d in anchor)))
  return Z
 assert len(Y)==34593;Z=orbs(Y);T=orbs(anchor)
 assert {(d,k)for d,k,a in Z if a}=={(d,k)for d,k,a in T};Z.sort(key=lambda s:(-s[2],s));f=h/'double_quad_ten_orbits.dat';f.write_text('\n'.join(' '.join(map(str,(i,k,a,*d)))for i,(d,k,a)in enumerate(Z))+'\n');print('PASS all 2235 physical coplanar quadruples -> 195 K-cyclic. Two disjoint cyclic planar quads plus arbitrary antipodal targets',len(Y),'physical H3 orbits',len(Z),'; common square axis and light external diameter incidence',len(anchor),'physical and',len(T),'H3 orbits, marked configurations',massign,flush=True)
if __name__=='__main__':main()

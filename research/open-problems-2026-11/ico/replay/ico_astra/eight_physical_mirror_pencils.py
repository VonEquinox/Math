"""Exact catalogue of all projective points outside the icosidodecahedron (including infinity) incident to six or more vertex chords. Each must be one of 15 points at infinity; all its 13 actual chords are orbits of a single genuine golden-coordinate plane reflection."""
from refined_cnf import O,sign,sub,mul
from construct_ico import build,add,neg,dot,U
from residual_screen import div
from itertools import combinations
from collections import Counter,defaultdict
from pathlib import Path
import subprocess,os,json,sys
h=Path(__file__).resolve().parent
def go():
 V,F=build();ch=list(combinations(range(30),2));P=defaultdict(set);dirs=defaultdict(set)
 for e,(i,j)in enumerate(ch):
  d=[sub(a,b)for a,b in zip(V[i],V[j])];q=next(z for z in d if z!=O);D=tuple(div(v,q)for v in d);dirs[D].add(e)
 # A pair of external skew-free chord lines has unique projective intersection: exact catalogue includes finite outside and infinity, membership is uniform because all native vertices lie on one sphere.
 if '--fresh'in sys.argv:subprocess.run([sys.executable,h/'gale_chords.py','30'],check=True)
 for line in Path('/tmp/ico_chords30.dat').read_text().splitlines()[1:]:
  i,j,q=map(int,line.split())
  if q<0:P[q].update((i,j))
 st=Counter(map(len,P.values()));assert st=={2:1980,3:140,4:30,5:72,13:15}
 gr=[(D,s)for D,s in dirs.items()if len(s)>=6];assert len(gr)==15 and all(len(s)==13 for d,s in gr)
 assert {frozenset(s)for d,s in gr}=={frozenset(s)for s in P.values()if len(s)>=6}
 ans=[]
 for d,s in gr:
  L=sorted(s);m=list(range(30));pm=sum(1<<j for j,v in enumerate(V)if sign(dot(v,d))>0);nm=sum(1<<j for j,v in enumerate(V)if sign(dot(v,d))<0);fx=((1<<30)-1)^(pm|nm);assert pm.bit_count()==nm.bit_count()==13 and fx.bit_count()==4
  for e in L:
   i,j=ch[e];m[i]=j;m[j]=i
  t=dot(d,d)
  for i,j in enumerate(m):
   a=dot(d,V[i]);a=add(a,a);assert all(mul(t,sub(v,w))==mul(a,x)for v,w,x in zip(V[i],V[j],d));assert m[j]==i
  assert {tuple(sorted(m[j]for j in f))for f in F}==set(F);ans.append((pm,nm,m,d))
 # transitivity under the physical symmetry group is established explicitly: close these 15 native reflection permutations and check their action on all 30 oriented halfspaces.
 G={tuple(range(30))};q=list(G)
 while q:
  p=q.pop()
  for _,_,m,_ in ans:
   x=tuple(m[j]for j in p)
   if x not in G:G.add(x);q.append(x)
 assert len(G)==120;H={r for a,b,c,d in ans for r in(a,b)}
 def act(m,f):return sum(1<<m[j]for j in range(30)if f>>j&1)
 assert {act(m,ans[0][0])for m in G}==H and len(H)==30
 with(h/'eight_physical_mirrors.dat').open('w')as f:
  print(len(ans),file=f)
  for a,b,m,d in ans:print(a,b,*m,file=f)
 print('PASS exact physical exterior pencil census',sorted(st.items()),'all fifteen centers of >=6 have 13 disjoint chords, are at infinity and are precisely the fifteen H3 mirrors. Each oriented physical hemicycle has 13 on either side and four fixed native vertices; exact order-120 physical reflection group transitive on 30 orientations.',flush=True)
if __name__=='__main__':go()

"""Codimension two, 6 genuinely deficient source circles on a single rank-one 2×3 group. All five corresponding actual U labels lie in the FULL 7D local-deformation space. Enumerate every positive projective grid of true target vertices, then test its five groupwise intrinsic supports. This is stronger than a generic six-point target subset."""
from positive_orbits import *
from construct_ico import U,diff,cross,dot,add,neg,sign
from residual_screen import div
from itertools import combinations,product
from collections import defaultdict,Counter
from fractions import Fraction as Q
from pathlib import Path
import json
def ids(x):
 k=next(y for y in x if y!=O);return tuple(div(y,k)for y in x)
def run():
 V=vs;D=list(combinations(range(30),2));C=defaultdict(set);le=[diff(V[a],V[b])for a,b in D]
 for i,(a,b)in enumerate(D):
  f=diff(V[b],V[a])
  for j,(c,d)in enumerate(D[:i]):
   if a in(c,d)or b in(c,d):continue
   g=diff(V[d],V[c]);h=diff(V[c],V[a]);o=cross(f,g)
   if all(x==O for x in o):X=ids(f+(O,))
   else:
    if dot(o,h)!=O:continue
    t,u=next((s,z)for s,z in combinations(range(3),2)if mul(f[s],g[z])!=mul(g[s],f[z]));det=sub(mul(f[t],g[u]),mul(f[u],g[t]));num=sub(mul(h[t],g[u]),mul(h[u],g[t]));sg=div(num,det)
    if sign(sg)>=0 and sign(sub(U,sg))>=0:continue
    X=ids(tuple(add(mul(det,z),mul(num,w))for z,w in zip(V[a],f))+(det,))
   C[X].update([i,j])
 def edge(X,e):
  a,b=e
  for s,t in ((a,b),(b,a)):
   # Let l_s v_s - l_t v_t = X in homogeneous coordinates; both l must be positive.
   p=diff(V[s],V[t]);q=next(i for i,z in enumerate(p)if z!=O);u=div(sub(X[q],mul(X[-1],V[t][q])),p[q]);v=sub(u,X[-1])
   if sign(u)>0 and sign(v)>0:return s,t,u,v
  raise AssertionError
 reps={};allgrid=set()
 for X,dset in C.items():
  if len(dset)<3:continue
  for cc in combinations(sorted(dset),3):
   es=[edge(X,D[k])for k in cc];G0=tuple(sorted((s,t)for s,t,u,v in es));assert len({k for p in G0 for k in p})==6
   def nor(q):return min(tuple(sorted(q)),tuple(sorted((b,a)for a,b in q)))
   Q0=nor(G0)
   if Q0 in allgrid:continue
   orb={nor([(g[32+s],g[32+t])for s,t in Q0])for g in G};allgrid|=orb;reps[Q0]=(len(orb),es)
 Y=json.loads((here/'full_vertex_cones30_1.json').read_text())['positive'];S=load(False);OK=[]
 def maxr(v):
  t=sum(1<<j for j in v);return sum(1<<i for i in range(32)if any(not(t&~c)and r>>i&1 for r,c in Y))
 for P,(w,es) in reps.items():
  z=[maxr([i for i,j in P]),maxr([j for i,j in P])];m=[maxr([i,j])for i,j in P];ng=0
  for k,pair in enumerate(P):
   for h,j in enumerate(pair):
    for i in range(32):
     if S[i][j]!=O and not((z[h]|m[k])>>i&1):ng+=1
  if ng==0:OK.append((P,w,es))
 print('all actual positive 2×3 target grids',len(allgrid),'H3 grid orbits',len(reps),'Γ-five-label SUPPORT pass',len(OK),'raw',sum(w for P,w,es in OK),flush=True)
 def st(v):return [[str(x)for x in q] for q in v]
 out=[{'grid':P,'mult':w,'signed_scales':[[s,t,*st([u,v])]for s,t,u,v in es]}for P,w,es in OK];(here/'gale_degenerate_grid6_pass.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
 # Complete census independent of numerical support scout always retained for exact replay starting from every genuine geometric grid.
 (here/'gale_degenerate_grid6_all.json').write_text(json.dumps([{'grid':P,'mult':w}for P,(w,es)in reps.items()],separators=(',',':'))+'\n')
if __name__=='__main__':run()

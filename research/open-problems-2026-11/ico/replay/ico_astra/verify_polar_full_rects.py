"""Independent exact verification that each true nonnegative Γ_Ppolar label is contained in one of the 680 published maximum support rectangles. Additional rectangle overestimates are harmless."""
from verify_full_vertex_space import val,p
from gale_full_vertex_space import prep,ker
from verify_full_vertex_cover import dotq,su
from positive_orbits import *
from construct_ico import U,add,neg
from fractions import Fraction as Q
import numpy as np,json,sys
from scipy.optimize import linprog
from functools import lru_cache
from collections import Counter
def main(replay=False):
 n=32;m=30;S,B,W=prep(n);D=len(W[0]);assert D==9;allm=(1<<m)-1;H=[[val(x)for x in h]for h in W]
 @lru_cache(None)
 def cl(a):
  bas=[]
  def red(z):
   z=z[:]
   for i,w in bas:
    k=z[i]
    if k:z=[(x-k*y)%p for x,y in zip(z,w)]
   return z
  for i,q in enumerate(H):
   if not(a>>i&1):continue
   z=red(q)
   if any(z):
    j=next(k for k,x in enumerate(z)if x);w=pow(z[j],-1,p);bas.append((j,[y*w%p for y in z]));bas.sort()
  r=len(bas);return (allm if r==D else sum(1<<i for i,z in enumerate(H)if not any(red(z)))),r
 def gmask(a,g):return sum(1<<g[32+i]for i in range(m)if a>>i&1)
 X=json.loads((here/'full_vertex_cones32_4.json').read_text());sc={allm^r:s for r,c,s,_ in X['all']};Y=set(map(tuple,X['positive']));assert len(Y)==680;file=here/'polar_full_cone_annihilators.json';saved={int(i):k for i,k in json.loads(file.read_text()).items()}if replay else {};seen={0};todo=[0];reps=0;bad=0;dest={}
 while todo:
  a=todo.pop()
  for b in B:
   if not(b&~a):continue
   h,r=cl(a|b)
   if h==allm or h in seen:continue
   orbit={gmask(h,g)for g in G};assert not(orbit&seen) and all(cl(o)==(o,r)for o in orbit);seen|=orbit;todo.append(h);reps+=1;F=ker([W[i]for i in range(m)if h>>i&1]);assert len(F)==D-r;A=[[dotq(w,k)for k in F]for w in W];raw=allm^h;assert sum(1<<i for i,u in enumerate(A)if any(x!=O for x in u))==raw
   r0=sc[h];assert not(r0&~raw)
   if r0:
    j0=sum(1<<j for j,q in enumerate(B)if not(q&r0));assert (r0,j0)in Y
   assert all(sc[gmask(h,g)]==gmask(r0,g) for g in G)
   if raw==r0:continue
   Z=[u for i,u in enumerate(A)if(raw^r0)>>i&1];assert Z;ld=[U]*len(Z)
   if replay:
    J=[]
    for i,z in saved[h]:J.append(i);ld[i]=tuple(map(Q,z))
   else:
    M=np.array([[fl(x)for x in u]for u in Z],dtype=float).T;x=linprog(np.ones(len(Z)),A_eq=M,b_eq=-M.sum(axis=1),bounds=(0,None),method='highs');assert x.success;J=[i for i,w in enumerate(x.x)if w>1.e-7];K=[[Z[j][i]for j in J]+[neg(su(u[i]for u in Z))]for i in range(len(F))];pv,L=ref(K);assert pv==list(range(len(J)))
    for k,i in enumerate(J):ld[i]=add(U,L[k][-1])
   assert all(sign(x)>0 for x in ld)and all(dotq(ld,[u[i]for u in Z])==O for i in range(len(F)));bad+=len(orbit);dest[h]=[[i,[str(q)for q in ld[i]]]for i in J]
 assert len(seen)==866; 
 if not replay:file.write_text(json.dumps(dest,separators=(',',':'))+'\n')
 print('PASS 865 proper polar flats;',reps,'H3 representatives; all exact ranks; true nonnegative supports lie in 680 rectangles;',bad,'proper positivity tightenings certified by strictly positive relations.',flush=True)
if __name__=='__main__':
 from left_fiber import ref
 main('replay'in sys.argv)

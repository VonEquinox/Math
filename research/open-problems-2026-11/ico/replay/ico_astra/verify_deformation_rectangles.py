"""Independent exact Q(phi) verification of complete numeric-support overestimate for a specified P/P° deformation cone. A real positive label is contained in a listed rectangle. No optimizer used in replay."""
from verify_full_vertex_space import val,p
from gale_full_vertex_space import prep,ker
from gale_partial_deformation import info
from verify_full_vertex_cover import dotq,su
from positive_orbits import *
from left_fiber import ref
from construct_ico import U,add,neg
from fractions import Fraction as Q
from functools import lru_cache
import json,numpy as np,sys
from scipy.optimize import linprog
def verify(n,D,replay=False):
 if n==32 and not D:S,B,W=prep(n);assert len(W[0])==9
 elif n==32:
  from polar_partial_gamma import info as polarinfo
  S,A,B,I=polarinfo();exclude={j for t in D for j in I[t]};W=list(zip(*ker([w for i,w in enumerate(A)if i not in exclude])))
 else:
  S,B,A,K=info();W=list(zip(*ker([row for j,row in enumerate(A)if j not in D])))
 m=len(W);dim=len(W[0]);allm=(1<<m)-1;H=[[val(x)for x in w]for w in W];dkey='_'.join(map(str,D))
 group=[g for g in G if {(g[j]if n==32 else g[32+j])for j in D}==set(D)]
 src=here/(f'polar_partial_gamma_{dkey}.json'if n==32 and D else 'full_vertex_cones32_4.json'if n==32 else f'partial_gamma_cones_{dkey}_1.json'if D else 'full_vertex_cones30_1.json');X=json.loads(src.read_text());sc={allm^r:s for r,c,s,h in X['all']};Y=set(map(tuple,X['positive']))
 f=here/(f'polar_partial_gamma_anns_{dkey}.json'if n==32 and D else 'polar_full_cone_annihilators.json'if n==32 else f'gamma_cone_full_anns_{dkey}.json');saved={int(i):v for i,v in json.loads(f.read_text()).items()}if replay else {}
 def gm(mask,g):return sum(1<<(g[32+i]if n==32 else g[i])for i in range(m)if mask>>i&1)
 @lru_cache(None)
 def closure(a):
  bas=[]
  def red(z):
   z=z[:]
   for i,w in bas:
    k=z[i]
    if k:z=[(s-k*t)%p for s,t in zip(z,w)]
   return z
  for i,h in enumerate(H):
   if a>>i&1:
    z=red(h)
    if any(z):
     j=next(i for i,w in enumerate(z)if w);u=pow(z[j],-1,p);bas.append((j,[x*u%p for x in z]));bas.sort()
  r=len(bas);return (allm if r==dim else sum(1<<i for i,z in enumerate(H)if not any(red(z)))),r
 seen={0};todo=[0];rct=bc=0;dest={}
 while todo:
  a=todo.pop()
  for x in B:
   if not(x&~a):continue
   h,r=closure(a|x)
   if h==allm or h in seen:continue
   orb={gm(h,g)for g in group};assert not(orb&seen)and all(closure(o)==(o,r)for o in orb);seen|=orb;todo.append(h);rct+=1;V=ker([W[i]for i in range(m)if h>>i&1]);assert len(V)==dim-r
   R=[[dotq(w,k)for k in V]for w in W];raw=allm^h;assert raw==sum(1<<i for i,u in enumerate(R)if any(y!=O for y in u))
   s=sc[h];assert not(s&~raw)and all(sc[gm(h,g)]==gm(s,g)for g in group)
   if s:assert (s,sum(1<<j for j,q in enumerate(B)if not(q&s)))in Y
   if raw==s:continue
   Z=[u for i,u in enumerate(R)if(raw^s)>>i&1];z=[U]*len(Z)
   if replay:
    J=[]
    for i,w in saved[h]:J.append(i);z[i]=tuple(map(Q,w))
   else:
    F=np.array([[fl(w) for w in u]for u in Z]).T;t=linprog(np.ones(len(Z)),A_eq=F,b_eq=-F.sum(axis=1),bounds=(0,None),method='highs');assert t.success
    J=[i for i,w in enumerate(t.x)if w>1.e-7];T=[[Z[j][i]for j in J]+[neg(su(u[i]for u in Z))]for i in range(len(V))];pi,L=ref(T);assert pi==list(range(len(J)))
    for k,i in enumerate(J):z[i]=add(U,L[k][-1])
   assert all(sign(w)>0 for w in z)and all(dotq(z,[u[i]for u in Z])==O for i in range(len(V)));bc+=len(orb);dest[h]=[[i,[str(w)for w in z[i]]]for i in J]
 assert set(sc)==seen-{0};assert Y=={(s,sum(1<<j for j,q in enumerate(B)if not(q&s)))for s in sc.values()if s}
 if not replay:f.write_text(json.dumps(dest,separators=(',',':'))+'\n')
 print('PASS full exact deformation cone',n,'exceptional target rows',D,': dim',dim,'flats',len(seen)-1,'symmetry reps',rct,'positive-mask tightenings',bc,'admissible rectangles',len(Y),flush=True)
if __name__=='__main__':verify(int(sys.argv[1]),list(map(int,[x for x in sys.argv[2:]if x!='replay'])),'replay'in sys.argv)

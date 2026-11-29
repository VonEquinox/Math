"""Four active targets, common-plane cap FIVE. On affinely independent physical targets: five occupied slots, quotient rank one, all nonzero-slot marks form a tree on this signed line, with optional one zero-slot singleton. Solve all joint labelled height/edge-scale constraints, not a rectangle positive-support fiction."""
from polar_rankone_five_bands import pre,S,O,add,sub,mul,neg,div,h,fl,keyq,sign,sumq
from polar_partial_gamma import info
from polar_rankone_joint import profiles
from polar_capacity_census import reps
from positive_orbits import G
from polar_grid_data import F,fs
from construct_ico import diff
from gale_full_vertex_space import ref,ker
from itertools import combinations
from collections import Counter
from functools import lru_cache
import numpy as np,sys
one=(1,0)
def scaled(a,b):return a if b==1 else neg(a)if b==-1 else O
def prlist(D):
 G0=[g for g in G if {g[j]for j in D}==set(D)];p=profiles(D);crop=lambda t,g:sum(1<<g[j]for j in D if t>>j&1);return sorted({min(tuple(sorted(crop(t,g)for t in x))for g in G0)for x in p})
def shape(D,pr,B):
 s=len(pr);js=[[l for l,t in enumerate(pr)if t>>j&1]for j in D];si=[(D[k],a[0])for k,a in enumerate(js)if len(a)==1];edges=[(D[k],a[0],a[1])for k,a in enumerate(js)if len(a)==2];assert len(pr)>=2 and len(si)<=2 and len(si)+len(edges)==len(D)
 P={l for j,a,b in edges for l in(a,b)};assert len(P)==len(edges)+1 and not(P&{a for j,a in si});n=len(edges);root=min(P);co={root:(1,tuple([0]*n))};todo=[root]
 while todo:
  a=todo.pop();d,z=co[a]
  for k,(j,b,c)in enumerate(edges):
   if a not in (b,c):continue
   v=(b+c)-a
   if v in co:continue
   y=[-x for x in z];y[k]+=1;co[v]=(-d,tuple(y));todo.append(v)
 if set(co)!=P:return None
 nb=len(B);raw={};eq=[];non=[];zrows=[]
 for l,(d,z)in co.items():
  arr=[tuple(scaled(q[i],d)for q in B)+tuple(scaled(S[i][j],z[k])for k,(j,a,b)in enumerate(edges))for i in range(30)];raw[l]=arr
  for i,r in enumerate(arr):
   if any(S[i][j]==O for j,a,b in edges if l in(a,b)):eq.append(r)
   else:non.append(r)
 for k in range(n):zrows.append(tuple(O for _ in B)+tuple(one if e==k else O for e in range(n)));non+=zrows[-1:]
 K=ker(eq);gg=lambda r:tuple(sumq(mul(v,w)for v,w in zip(r,k)if v!=O and w!=O)for k in K);rows={l:[gg(r)for r in a]for l,a in raw.items()};S2=[gg(r)for r in zrows];ineq=set(v for v in [gg(r)for r in non]if any(x!=O for x in v))
 return K,rows,S2,ineq,si
def main():
 _,_,ms,V=pre([]);p=ref(list(zip(*V)))[0];B=[V[i]for i in p];assert len(B)==9
 totals=Counter();rr=0
 for D,orb in reps(4):
  pp=[tuple(div(x,F[fs[j]][1])for x in F[fs[j]][0])for j in D];aff=len(ref([diff(u,pp[0])for u in pp[1:]])[0]);P=prlist(D);todo=[(i,x)for i,x in enumerate(P)if len(x)<=5 and max(sum(int(t>>j&1)for t in x)for j in D)<=2];H=Counter()
  if aff==3:
   for i,x in todo:
    if len(x)!=5:continue
    dat=shape(D,x,B)
    if dat is None:H['cycle']+=1;continue
    K,rows,zs,I,si=dat;d=len(K);H[d,len(I)]+=1;rr+=1
    # Joint linear feasibility heuristic ONLY for diagnosing the exact shape-cone dimension; declared results elsewhere require checked field Farkas/ray witnesses.
    from scipy.optimize import linprog
    aa=[];bb=[]
    for r in I:aa.append([-fl(v)for v in r]);bb.append(0)
    for r in zs:aa.append([-fl(v)for v in r]);bb.append(-1)
    for n in rows:
     aa.append([-sum(fl(r[a])for r in rows[n])for a in range(d)]);bb.append(-1)
    ok=d and linprog(np.zeros(d),A_ub=np.array(aa),b_ub=np.array(bb),bounds=(None,None),method='highs').success;totals['numerically_feasible'if ok else 'numerically_impossible']+=1
    print('line-profile',D,i,'shape_dim',d,'inequalities',len(I),'positive numerically',bool(ok),'singleton',len(si),flush=True)
  print('target',D,'phys',orb,'aff',aff,'profiles',len(P),'marked <=5',sum(len(x)<=5 for x in P),'line-eligible',len(todo),'exact dimension counts',dict(H),flush=True)
 print('TOTAL independent physical four-target profile geometries',rr,dict(totals),flush=True)
if __name__=='__main__':main()

"""H3-equivariant homogeneous direction superset under a split or ramified prime: use the six normalized zone-even coefficient coordinates modulo their common vector; this real H3 action is exactly literal permutations. Transport all primitive integral annihilators over each physical target-face stabilizer prior to reducing; this saturates accidental weak tests safely and preserves finite symmetry."""
from polar_balanced_grouped_twelve import *
from polar_dd_audit import dd
from positive_orbits import G
from itertools import product,combinations
from math import gcd,lcm
from collections import defaultdict,Counter
from functools import lru_cache
import numpy as np,json,sys
from pathlib import Path
def build(p,ph,data=False):
 ms,U=None,None;_,_,ms,V=pre([]);ids=[0,1,2,3,7,8,16,19,30,50,53,60];opp={i:vs.index(tuple(neg(a)for a in v))for i,v in enumerate(vs)};cp=[(i,k)for i,k in opp.items()if i<k];even=lambda a:[add(a[i],a[j])for i,j in cp];A={}
 for v in ids:A.setdefault(nor(even(V[v])),[]).append(v)
 assert len(A)==6 and all(len(u)==2 for u in A.values());A=list(A.values());E=[even(V[u[0]])for u in A];hh=even([r[0]for r in S]);pvs,rr=ref([list(u)+[a]for u,a in zip(zip(*E),hh)]);assert pvs==list(range(6));coef=[r[-1]for r in rr[:6]];N=[[mul(c,x)for x in e]for c,e in zip(coef,E)];assert all(sumq(u)==a for u,a in zip(zip(*N),hh))
 ix=ref(N)[0];assert len(ix)==6;B=[[e[i]for e in N]for i in ix];nr=[];reprs={}
 for h0 in V:
  z=even(h0);pv,rows=ref([q+[z[i]]for i,q in zip(ix,B)]);a=[r[-1]for r in rows[:6]];assert pv==list(range(6))and all(sumq(mul(x,y)for x,y in zip(a,v))==b for v,b in zip(zip(*N),z));nr.append(tuple(sub(x,a[5])for x in a[:5]))
 def act(c,g):return sum(1<<g[j]for j in range(32)if c>>j&1)
 axes=[]
 for g in G:
  Eim=[]
  for i,a in enumerate(A):
   h0=V[a[0]];hv=[O]*30
   for j,v in enumerate(h0):hv[g[32+j]]=v
   W=[mul(coef[i],x)for x in even(hv)];Eim.append(N.index(W))
  assert len(set(Eim))==6;axes.append(tuple(Eim))
 dr=[(0,)*i+(1,)+q for i in range(5)for q in product(range(p),repeat=4-i)];di={v:i for i,v in enumerate(dr)};L=len(dr);F=np.array(dr,dtype=np.int64)
 def fieldmap(a,ts):
  iv=[a.index(i)for i in range(6)];ext=ts+(0,);y=tuple((ext[i]-ext[iv[5]])%p for i in iv[:5]);k=next(y0 for y0 in y if y0);ki=pow(k,-1,p);return di[tuple((ki*y0)%p for y0 in y)]
 gproj={a:np.array([fieldmap(a,ts)for ts in dr],dtype=np.int32)for a in set(axes)};Y,_=dd([],'/tmp/ico_polar_dd');dic={c:r for r,c in Y if c.bit_count()>=2};assert len(dic)==648
 if data:return nr,ms,dic,axes,dr,gproj
 sets={};todo=set(dic);rct=0
 while todo:
  c=min(todo);r=dic[c];ww=[v for t,v in zip(ms,nr)if not(t&~r)];L0=ker(ww);cc=[]
  for l in L0:
   d=lcm(*(u.denominator for x in l for u in x));vec=[int(d*u)for x in l for u in x];z=gcd(*vec);cc.append([((vec[2*i]//z)+ph*(vec[2*i+1]//z))%p for i in range(5)])
  ok=np.all((F@np.array(cc,dtype=np.int64).T)%p==0,axis=1)if cc else np.ones(len(F),dtype=bool);ims={act(c,g)for g in G};assert ims<=todo;todo-=ims;stab=ok.copy()
  for g,a in zip(G,axes):
   if act(c,g)==c:stab[gproj[a]]&=ok
  for g,a in zip(G,axes):
   v=act(c,g);arr=np.zeros(len(F),dtype=bool);arr[gproj[a]]=stab
   if v in sets:assert np.array_equal(sets[v],arr)
   else:sets[v]=arr
  rct+=1
 # universal target action is represented literally, so one test per projective H3 orbit suffices.
 todo=set(range(len(dr)));C=sorted(sets);rows=[]
 while todo:
  i=min(todo);orb={int(g[i])for g in gproj.values()};assert orb<=todo;todo-=orb;rows.append([i,len(orb),[c for c in C if sets[c][i]]])
 Path(f'polar_balanced_equivariant_p{p}r{ph}.json').write_text(json.dumps({'prime':p,'phi':ph,'physical_face_orbits':rct,'degree6_permutations':len(gproj),'directions':len(dr),'orbits':rows},separators=(',',':'))+'\n');print('PASS H3 acts on six normalized even generators exactly as',len(gproj),'distinct axis permutations, full shape faces',rct,'orbits, projective direction reduction',p,ph,len(dr),'to',len(rows),'admissible face counts range',min(len(z[2])for z in rows),max(len(z[2])for z in rows),flush=True)
if __name__=='__main__':build(*map(int,sys.argv[1:]))

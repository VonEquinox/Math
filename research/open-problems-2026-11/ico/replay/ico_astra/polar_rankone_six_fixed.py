"""Only six-target, intrinsic-rank-one 6D polar constellation. Its six common-plane shapes are fully identifiable, not merely supported rectangles."""
from polar_value_capacity import pre
from polar_rankone_joint import profiles,S,dd,h
from refined_cnf import O,sign
from construct_ico import mul,add,sub
from residual_screen import div
from gale_full_vertex_space import ref
from polar_grid_data import F,fs,diff,cross,dot
from itertools import combinations
from collections import Counter
from fractions import Fraction as Q
from functools import cmp_to_key
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
import numpy as np,json,sys
from positive_orbits import G
def sumq(a):
 s=O
 for v in a:s=add(s,v)
 return s
def main():
 D=(0,2,4,6,8,14);Pset=profiles(D);assert len(Pset)==1;P=next(iter(Pset));_,_,M,V=pre([]);cols=[];vc=[tuple(div(x,F[f][1])for x in F[f][0])for f in fs];assert len({F[fs[j]][1]for j in D})==1
 for t in P:
  jj=[j for j in D if t>>j&1];zero=[j for j in D if not(t>>j&1)];assert len(jj)==len(zero)==3;a,b,c=zero;n=cross(diff(vc[b],vc[a]),diff(vc[c],vc[a]));pos=[dot(n,diff(vc[j],vc[a]))for j in jj];assert all(x==pos[0]!=O for x in pos)
  R=[a for a,x in enumerate(M)if all(all(not(x>>i&1)or S[i][j]!=O for i in range(30))for j in jj)];assert len(R)==2;cols.extend([(t,v)for v in R])
 assert any(dot(cross(diff(vc[b],vc[a]),diff(vc[c],vc[a])),diff(vc[d],vc[a]))!=O for a,b,c,d in combinations(D,4))
 H=[[V[v][i]if(t>>j&1)else O for t,v in cols]+[S[i][j]]for j in D for i in range(30)];pi,R=ref(H);assert pi==list(range(12));co=[R[a][-1]for a in range(12)];assert all(sign(c)>0 for c in co)
 U={t:[sumq(mul(co[k],V[v][i])for k,(b,v)in enumerate(cols)if b==t)for i in range(30)]for t in P}
 for j in D:
  for i in range(30):assert sumq(U[t][i]for t in P if t>>j&1)==S[i][j]
 print('PASS identify six marked plane rays: 12 underlying golden extreme-ray coefficients, 180 scalar equations, full rank12, unique positive coefficient tuple',co,flush=True)
 Dset=set(D);G0=[g for g in G if {g[j]for j in D}==Dset];low={};allW={};minq=lambda x:min(x,key=cmp_to_key(lambda a,b:sign(sub(a,b))))
 for j in range(32):
  if j in D:continue
  cap={t:minq(div(S[i][j],U[t][i])for i in range(30)if U[t][i]!=O)for t in P}
  for i in range(30):
   a=sub(S[i][j],sumq(mul(U[t][i],cap[t])for t in P))
   if sign(a)>0:low[i,j]=a
 print('actual outside-shape strictly forced original cells',len(low),'of 840; no-plane contributions',sum(v==S[i][j]for (i,j),v in low.items()),flush=True)
 E=sorted(low);es=set(E);orbs=[]
 while es:
  i,j=min(es);o={(g[32+i],g[j])for g in G0};assert o<=es;es-=o;orbs.append(o)
 Y,N=dd(D,'/tmp/ico_polar_dd');m=len(E);I={e:n for n,e in enumerate(E)};Rset=set()
 for r,c in Y:
  a=tuple(t for t,(i,j)in enumerate(E)if r>>i&c>>j&1)
  if a:Rset.add(a)
 Rlist=sorted(Rset);M1=np.array([[sum(1 for e in o if I[e]in es0)for o in orbs]for a in Rlist if(es0:=set(a))],dtype=np.int16);M1=np.unique(M1,axis=0);sz=np.array(list(map(len,orbs)),np.int64);z=linprog(-sz,A_ub=csc_matrix(M1),b_ub=np.ones(len(M1)),bounds=(0,None),method='highs');assert z.success
 w=np.rint(z.x*10**7).astype(np.int64);n=int(sz@w);mx=int(np.max(M1@w));print('actual rank-six boundary forced exterior fractional covering demand/max',n,mx,'ratio',n/mx,'distinct exterior rectangle traces',len(Rlist),'cell classes',len(orbs),flush=True)
 # This leaf uses an exact LOWER bound on the true exterior entry and UPPER original cross values, rather than requiring base marks to vanish.
 allW={e:int(w[t])for t,o in enumerate(orbs)for e in o};B=[[b for b,(p,q)in enumerate(E[:t])if i!=p and j!=q and sign(sub(mul(low[i,j],low[p,q]),mul(S[i][q],S[p][j])))>0]for t,(i,j)in enumerate(E)]
 if n<=4*mx or n>5*mx:return
 with open('/tmp/ico_rankone6_fixed_5.dat','w')as f:
  print(m,len(Rlist),mx,file=f)
  for e,b in zip(E,B):print(allW[e],len(b),*b,file=f)
  for a in Rlist:print(len(a),*a,file=f)
if __name__=='__main__':main()

"""Pencil in a five-dimensional *balanced* outer for Z: each of twelve true label heights must serve more than one column. Their even parts modulo the fixed slab-constant vector live in a common 2-plane of a 5-space. The nonzero Pluecker vector must annihilate every wedge pair in each true face's annihilator."""
from polar_rankone_five_bands import pre,S,O,add,sub,mul,neg,div,h
from positive_orbits import vs
from gale_full_vertex_space import ref,ker
from itertools import combinations
from math import gcd,lcm
from functools import reduce
from collections import Counter
import json,sys
def build(p,ph,path):
 _,_,ms,V=pre([]);opp={i:vs.index(tuple(neg(x)for x in v))for i,v in enumerate(vs)};ps=[(i,j)for i,j in opp.items()if i<j];assert len(ps)==15
 tab=[tuple(add(S[i][j],S[k][j])for i,k in ps)for j in range(32)];assert len(set(tab))==1;fix=tab[0]
 def proj(v):
  e=[add(v[i],v[k])for i,k in ps];return [sub(mul(x,fix[0]),mul(e[0],y))for x,y in zip(e[1:],fix[1:])]
 assert len(ref(V)[0])==9 and len(ref(S)[0])==4;W=[proj(v)for v in V];I=ref(W)[0];assert len(I)==5;W=[tuple(v[i]for i in I)for v in W]
 for j in range(32):
  assert all(u==O for u in proj([r[j]for r in S]));assert len(ref([r for r in S if r[j]==O])[0])==3
 X=json.loads((h/'polar_value_table_full.json').read_text());M=max(sum(v for j,v in s)for r,c,s in X['rectangles']);D=sum(X['demand']);assert D-11*M>max(X['demand']);faces=[(r,c)for r,c,s in X['rectangles']if sum(v for j,v in s)>=D-11*M];assert len(faces)==588;rows=[];hist=Counter();U=(1,0)
 for r,c in faces:
  rr=[v for v,m in zip(W,ms)if not(m&~r)and any(x!=O for x in v)];B=[] if not rr else ker(rr)
  if not rr:B=[[U if i==j else O for j in range(5)]for i in range(5)]
  hist[5-len(B)]+=1;q=[]
  for a,b in combinations(B,2):
   w=[sub(mul(a[i],b[j]),mul(a[j],b[i]))for i,j in combinations(range(5),2)];de=lcm(*(v.denominator if hasattr(v,'denominator')else 1 for x in w for v in x));b0=[int(v*de)for u in w for v in u];g=gcd(*b0)
   if not g:continue
   t=[((b0[2*i]+ph*b0[2*i+1])//g)%p for i in range(10)];q.append(t)
  rows.append(q)
 assert (ph*ph-ph-1)%p==0
 with open(path,'w')as f:
  print(p,len(faces),file=f)
  for q in rows:print(len(q),*(t for v in q for t in v),file=f)
 print('PASS dimension of full balanced height space 9, projected translated-even residual dimension 5, rank-four original slack space is exactly kernel; every 12-label slot must actually touch ≥2 target columns:',D-11*M,'>',max(X['demand']),'actual admissible face projected ranks',dict(hist),'prime and phi',p,ph,flush=True)
if __name__=='__main__':build(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3])

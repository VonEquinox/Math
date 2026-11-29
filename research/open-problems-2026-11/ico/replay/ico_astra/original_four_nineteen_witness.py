"""Explicit four-polytope with 19 vertices whose hyperplane section is the regular icosidodecahedron. Exact factorizations normalize rays; rank=5 and membership of the true slack cone gives equality of the section. This is not an extension with eleven facets."""
from original_twodef_width20_locus import h,geom,SS,canon,O,Q,div,neg,add,mul,sub,sign,sumq,keyq
from original_balanced_real import ref,ker
from gamma_dd_census import A
from fractions import Fraction as F
from functools import reduce
from itertools import combinations
from pathlib import Path
import json,sys
from math import lcm,gcd
D=(0,2,23,29);k='_'.join(map(str,D))
def encode(a):return [[str(x),str(y)]for x,y in a]
def witness():
 raw=json.loads((h/f'original_small_{k}_basis.json').read_text());I=[j for j,R in raw];assert set(I)==set(range(30))-set(D);u=[[[tuple(map(Q,v))for v in row]for row in gs]for j,gs in raw];beta=((Q(0),Q(0)),(Q(0),Q(0)),(Q(1),Q(0)),(Q(2),Q(0)));E,Y=geom(beta,I,u);S=[tuple(x)for x in zip(*SS)];Z=[S[j]for j in D];X=[{},{}]
 for side in (0,1):
  for a in Y[side]:
   r=canon(a)
   if r not in X[side]:X[side][r]=len(Z);Z.append(r)
 assert [len(t)for t in X]==[9,6]and len(Z)==19 and len(set(Z))==19
 F=[[O for j in range(30)]for r in Z];one=(Q(1),Q(0))
 for i,j in enumerate(D):F[i][j]=one
 for i,j in enumerate(I):
  x,y=Y[0][i],Y[1][i];z=[add(a,b)for a,b in zip(x,y)];v=next(l for l in range(32)if S[j][l]!=O);l=div(z[v],S[j][v]);assert sign(l)>0 and all(mul(l,b)==a for a,b in zip(z,S[j]));a,b=canon(x),canon(y);ii=next(i for i,q in enumerate(a)if q!=O);jj=next(i for i,q in enumerate(b)if q!=O);F[X[0][a]][j]=div(x[ii],l);F[X[1][b]][j]=div(y[jj],l)
 assert all(sign(x)>=0 for row in Z+F for x in row)
 assert all(sumq(mul(r[i],F[a][j])for a,r in enumerate(Z))==S[j][i]for i in range(32)for j in range(30))
 assert len(ref(Z)[0])==len(ref(Z+S)[0])==5 and len(ref(S)[0])==4
 A1=[j for j,r in enumerate(A)if any(sumq(mul((Q(a),Q(0)),x)for a,x in zip(r,v))!=O for v in Z)];assert tuple(A1)==D
 # Each kernel extreme ray has a supporting face from its zero coordinates. If larger, certify linear separation by facets of cone section below.
 supp=[sum(1<<i for i,x in enumerate(z)if x!=O)for z in Z]
 print('19 column supports including equalities',len(set(supp)),'orthant-exposed singleton supports',sum(not any(i!=j and not sj&~si for j,sj in enumerate(supp))for i,si in enumerate(supp)),flush=True)
 C=ref(Z)[0];H=[tuple(v[i]for i in C)for v in Z];p=ker([tuple(v[i]for i in C)for v in S]);assert len(p)==1;z=[sign(sumq(mul(a,b)for a,b in zip(p[0],x)))for x in H];assert sorted([z.count(1),z.count(-1)])==[6,9]and z.count(0)==4
 out=dict(defect=list(D),source_columns=[encode(x)for x in Z],target_coefficients=[encode(x)for x in F],generator_sides=z,rank_rows=C)
 f=h/'original_four_nineteen_witness.json';f.write_text(json.dumps(out,separators=(',',':'))+'\n')
 print('PASS exact concrete original 19-generator nonnegative section witness (32x19 times 19x30 equals native slack), ranks 5 and 4, true defects',D,'section signs',z,'generator ranks and scalar antirays verified',flush=True)
 return Z,H
def facets(H):
 F={};I=set(range(len(H)))
 for J in combinations(I,4):
  k=ker([H[j]for j in J])
  if len(k)!=1:continue
  s=[sumq(mul(a,b)for a,b in zip(k[0],x))for x in H];sg=set(map(sign,s))
  if 1 in sg and -1 in sg:continue
  assert sg!={0};u=k[0]
  if -1 in sg:u=tuple(map(neg,u));s=list(map(neg,s))
  m=sum(1<<i for i,a in enumerate(s)if a==O);F[m]=s
 for i,x in enumerate(H):
  zero=[m for m in F if m>>i&1];v=set(range(len(H)))
  for m in zero:v&={j for j in I if m>>j&1}
  assert v=={i}
 out=dict(masks=list(sorted(F)),S=[encode(F[m])for m in sorted(F)])
 (h/'original_four_nineteen_facets.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
 print('PASS exact genuine vertex proof via independently rebuilt facets: all 19 are extreme, four-dimensional outer with',len(F),'facets',flush=True)
if __name__=='__main__':Z,H=witness();facets(H)

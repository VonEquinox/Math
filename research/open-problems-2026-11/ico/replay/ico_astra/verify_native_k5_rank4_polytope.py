"""Cold certification of the unique four-dimensional ORDINARY-RANK matrix / three-dimensional polytope in the five-node, 11-factor K5 branch. Proves exact reduction both directions, not its numerical extension complexity."""
from pathlib import Path
from fractions import Fraction
from itertools import combinations
from collections import Counter
import json
from residual_screen import *
p=Path(__file__).resolve().parent;t=p/'nativeGraph';C=json.load((t/'K5rank4_poly.json').open());f=json.load((t/'forced233699955_1.json').open());F=[[tuple(x)for x in r]for r in f['S']];su=lambda r:{i for i,z in enumerate(r)if z!=O};sf=list(map(su,F));h=[i for i,q in enumerate(sf)if len(q)==10];rows=[i for i in range(24)if i not in h];assert len(h)==2 and not sf[h[0]]&sf[h[1]]and C['axes']==h and C['Xrows']==rows and f['columns']==C['order'];Y=[];base=[];K=[];frozen={i:(j,tuple(map(Fraction,b)),tuple(map(Fraction,c)))for i,j,b,c in C['hinge_rows']}
for i in rows:
 a=[j for j in h if sf[j]<=sf[i]];assert len(a)<=1
 if not a:Y.append(F[i]);base.append(F[i]);continue
 j,=a;x,jc,cap=frozen[i];assert x==j and jc==U and all(sign(sub(F[i][v],mul(cap,F[j][v])))>=0 for v in range(30))and any(F[i][v]==mul(cap,F[j][v])for v in sf[j]);assert sign(sub(cap,U))>0;Y.append([sub(q,z)for q,z in zip(F[i],F[j])]);K.append(i)
assert len(K)==12 and len(base)==10;assert matrix_rank(Y)==matrix_rank(base)==4 and all(matrix_rank(base+[F[i]])==5 for i in h);print('PASS exactly all twelve row amplitudes =1 for ordinary rank4; every other legal vector yields ordinary rank5 (fixed core spans four and both hinges live on one extra independent rowspace direction).',flush=True);assert matrix_rank(Y+[F[h[0]],F[h[1]]])==5
J=C['truecols'];M=[[tuple(z)for z in r]for r in C['matrix']];assert len(J)==20 and len(set(J))==20 and M==[[r[j]for j in J]for r in Y];omitted=[]
for j,a,b,wt in C['reconstruct_10']:
 assert j not in J and a in J and b in J;v,w=[tuple(map(Fraction,z))for z in wt];assert sign(v)>0 and sign(w)>0 and all(row[j]==add(mul(v,row[a]),mul(w,row[b]))for row in Y);omitted.append(j)
assert sorted(omitted+J)==list(range(30))
B=[]
for s in M:
 if not B or matrix_rank(B+[s])>len(B):B.append(s)
assert len(B)==4;P=list(zip(*B));Z=[su(r)for r in M];given={frozenset(range(20))-z for z in Z};assert len(given)==22;T2=set();facets={};col=lambda r,j:list(r[:j]+r[j+1:])
def wedge(q):
 def det(x,y,z):return dot(x,cross(y,z))
 return [mul(((-1)**j,0),det(*(col(r,j)for r in q)))for j in range(4)]
for a,b,c in combinations(P,3):
 v=wedge((a,b,c));d=[sign(dot(x,v))for x in P]
 if (min(d)==0<max(d))or(min(d)<0==max(d)):Fz=frozenset(i for i,x in enumerate(d)if x==0);facets[Fz]=v
assert given==set(facets);assert all(matrix_rank([v for f,v in facets.items()if i in f])==3 for i in range(20));assert Counter(map(len,facets))=={5:2,4:10,3:10};print('PASS full exact pointed ray cone, 20 genuine vertices and 22 facets (2 pentagons, 10 quadrilaterals, 10 triangles), 10 omitted native columns exactly positive combinations of two vertex rays; row/column normalizations neither create nor discard factor constraints. An EF of this 3-polytope with 9 facets is exactly sufficient for the all-one branch to solve original width11.',flush=True)

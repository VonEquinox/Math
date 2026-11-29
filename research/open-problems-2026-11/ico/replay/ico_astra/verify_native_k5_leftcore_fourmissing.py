"""Derive the four unavailable axial facets exactly in Q(phi). Anchor on the
other top row and any fixed square sign convention; do not read elimination
levels or missing faces produced by the discovery computation."""
from native_graph_k5_rank4_local import *
from fractions import Fraction
from functools import cmp_to_key
from native_graph_k5_leftcore_rgs_orbits import GP,gperm
from itertools import permutations
z=t/'cal2';P0=json.load((z/'leftCoreProof.json').open());VV=[[tuple(Fraction(y)for y in x)for x in r]for r in P0['vertices']];L=json.load((z/'leftAllSlotModels.json').open());n,m,G,W=L[0];assert (n,m)==(4,4);L1=[G[i*m:(i+1)*m]for i in range(4)];assert all(j>=0 for r in L1[:2]for j in r)
# Four column pair sums X_i^1-X_i^0 agree. Pin the first of the second
# row to its canonical norm; not necessary that this agrees with the prior gauge.
eq=[]
for j in range(3):
 for i in reversed(range(10)):
  a=[O]*8
  for h in range(2):
   s=(U,neg(U))[h];a[h*4+j]=mul(s,VV[L1[h][j]][i]);a[h*4+3]=neg(mul(s,VV[L1[h][3]][i]))
  eq.append(a)
N=null(eq);assert len(N)==1;sc=[div(v,N[0][4])for v in N[0]];assert all(sign(v)>0 for v in sc)
X=[[mul(sc[j+4],v)for v in VV[L1[1][j]]]for j in range(4)]
gone=set(range(10));bounds=[];unseen=set()
for i in(2,3):
 c0=[j for j in range(4)if L1[i][j]>=0];assert len(c0)==1;c=c0[0];e=VV[L1[i][c]]
 D=[[sub(a,b)for a,b in zip(x,X[c])]for x in X];assert all(sign(v)>=0 for v in e)
 a=max([O]+[div(neg(d),f)for v in D for f,d in zip(e,v)if f!=O],key=cmp_to_key(lambda a,b:sign(sub(a,b))));bounds.append(a)
 for j in range(4):
  if j==c:continue
  for k,(v,d)in enumerate(zip(e,D[j])):
   v0=add(mul(v,a),d);assert sign(v0)>=0
   if v0==O:gone.discard(k)
assert gone=={6,7,8,9};assert all(any(y[j]!=O for j in gone)for y in VV)
print('PASS exact 2x4 rank7, positive scales, four missed true faces',sorted(gone),'empty common section intersection; independently normalized t bounds',bounds,flush=True)
record=json.load((z/'leftEmptyBridgeDerivation.json').open());idx={v:int(k)for k,v in P0['match'].items()};oth={f:j for j,f in P0['otherTrue']};F=json.load((t/'K5rank6profileSpace.json').open())['rows']
for b in record:
 n,m,G,W=L[b['source']];k=b['label'];col=k-n;assert n==4 and m==5 and all(G[i*m+col]<0 for i in range(n));new=[[G[i*m+j]for j in range(m)if j!=col]for i in range(n)]
 ri=set()
 for H,(a,bb,fperm)in enumerate(gperm):
  h=GP[H];A=[[h[v]for v in x]for x in L1]
  for C in(A,list(zip(*A))):
   for p in permutations(range(4)):
    for q in permutations(range(4)):
     if all(C[p[i]][q[j]]==new[i][j]for i in range(4)for j in range(4)):ri.add(H)
 assert b['map']in ri;f=[gperm[b['map']][2][j]for j in gone];assert sorted(f)==b['missing'];assert list(map(oth.get,sorted(f)))==b['native_cols'] and [F[i]for i in sorted(f)]==b['fixedrow_ids']
 print('PASS physical stabilizer map, isolated source',k,'forced true native columns',b['native_cols'],flush=True)

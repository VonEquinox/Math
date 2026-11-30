#!/usr/bin/env python3
"""Necessary support-minimal width-eleven tests. Not equivalent to NMF."""
import argparse,json
from itertools import combinations
from pathlib import Path
from functools import lru_cache
from construct_ico import O, add as addq, mul, sub, sign, cross, dot, neg
from gale_full_vertex_space import ker
from polar_partial_gamma import info
p=argparse.ArgumentParser()
p.add_argument('slack');p.add_argument('graph');p.add_argument('out')
p.add_argument('rankU',type=int);p.add_argument('rankV',type=int)
p.add_argument('--private',action='store_true');p.add_argument('--gates');p.add_argument('--objective',choices=('total','U','V'),default='total');p.add_argument('--raw-hall',action='store_true')
a=p.parse_args()
ru,rv=a.rankU,a.rankV
assert (ru,rv) in [(7,7),(7,8),(8,7)]
K=11
D=json.loads(Path(a.slack).read_text())
S=[[tuple(x)for x in y]for y in D['S']]
assert len(S)==32 and len(S[0])==30
S1,PA,ZZ,I=info()
assert S1==list(zip(*S)) and O==(0,0)
G=json.loads(Path(a.graph).read_text())['edge']
assert set(map(tuple,G))=={(x,y)for x in range(6)for y in range(6)if x!=y}
n=0;F=[]
def var():
 global n
 n+=1;return n
one=var();F.append((one,))
def add(*v):
 if one not in v:F.append(tuple(x for x in v if x!=-one))
@lru_cache(None)
def or0(L):
 if not L:return -one
 if len(L)==1:return L[0]
 t=var();add(-t,*L)
 for v in L:add(-v,t)
 return t
def OR(L):return or0(tuple(sorted(set(L))))
def AND(L):return -OR([-x for x in L])
def ctr(L,t):
 q=[one]+[-one]*t
 for x in L:q=[one]+[OR([q[j],AND([q[j-1],x])])for j in range(1,t+1)]
 return q[t]
U=[[var()for _ in range(K)]for _ in S]
V=[[var()for _ in range(K)]for _ in S[0]]
for R,mx in [(U,rv-3),(V,ru-3)]:
 for row in R:
  add(ctr(row,2));add(-ctr(row,mx+1))
 for k in range(K):add(ctr([r[k]for r in R],2))
 for k,h in combinations(range(len(R)),2):
  A,B=R[k],R[h]
  add(*(AND([x,-y])for x,y in zip(A,B)))
  add(*(AND([y,-x])for x,y in zip(A,B)))
# Stable label symmetry: sorting columns of U only never constrains V
# on tied columns, and does not alter the support-count objective.
for k in range(K-1):
 eq=one
 for row in U:
  x,y=row[k:k+2];add(-eq,-x,y)
  eq=AND([eq,-AND([x,-y]),-AND([-x,y])])
# Two alternative one-side lex optima (never both in one model).
if a.objective in ('U','V'):
 raw=U if a.objective=='U'else V
 for k,l in combinations(range(K),2):
  add(*(AND([row[k],-row[l]])for row in raw))
  add(*(AND([row[l],-row[k]])for row in raw))
else:
 # Lex-minimize total support and, among ties, positives in U.
 for l in range(K):
  for k in range(K):
   if l==k:continue
   X=[AND([x[k],-x[l]])for x in U]
   Y=[AND([x[l],-x[k]])for x in V]
   add(*X,ctr(Y,2))
if a.raw_hall:
 # Deleting p actual labels loses at least p+1 native targets:
 # otherwise drop one lost target and repair the rest individually
 # to contradict that one arbitrary native puncture needs width≥11.
 for R in U,V:
  for p in range(2,5):
   for marks in combinations(range(K),p):
    add(ctr([OR([r[k]for k in marks])for r in R],p+1))
ids={}
for i,row in enumerate(S):
 for j,v in enumerate(row):
  if v==O:
   for k in range(K):add(-U[i][k],-V[j][k])
  else:
   H=[AND([U[i][k],V[j][k]])for k in range(K)]
   add(*H);ids[i,j]=H
assert len(ids)==840
if a.private:
 single={}
 for (i,j),T in ids.items():
  multi=ctr(T,2)
  single[i,j]=[AND([z,-multi])for z in T]
 nd=0
 for (i,j),(h,l) in combinations(ids,2):
  if i==h or j==l or (i,l)not in ids or (h,j)not in ids:continue
  if sign(sub(mul(S[i][j],S[h][l]),mul(S[i][l],S[h][j])))<=0:continue
  nd+=1
  for x,y in zip(single[i,j],single[h,l]):add(-x,-y)
 print('exact two-private rank-one determinant cuts',nd,flush=True)
if a.gates:
 masks=json.loads(Path(a.gates).read_text())
 for br,bc in masks:
  zz=[]
  for k in range(K):
   i=OR([u[k]for j,u in enumerate(U)if br>>j&1])
   j=OR([v[k]for l,v in enumerate(V)if bc>>l&1])
   zz.append(-AND([i,j]))
  add(-ctr(zz,2))
def local_values(A,phys):
 T=[]
 for q in A:
  qp=[i for i,x in enumerate(q)if sign(x)>0]
  qn=[i for i,x in enumerate(q)if sign(x)<0]
  assert qp and qn
  Z=[]
  for k in range(K):
   h,n=var(),var();Z.append((h,n))
   p=OR([phys[i][k]for i in qp]);z=OR([phys[i][k]for i in qn])
   add(-h,-n);add(-h,p);add(-n,z);add(-p,z,h);add(-z,p,n)
  T.append(Z)
 return T
# Exact original local A, integer signs.
tr=[len(f)==3 for f in D['facets']]
AP=[[(int(tr[i])*2-1,0)if S[i][j]==O else O for i in range(32)]for j in range(30)]
assert all(q.count((1,0))==q.count((-1,0))==2 for q in AP)
assert all(dot(q,c)==O for q in AP for c in zip(*S))
assert all(sum((int(x==m)-int(y==m))*r[i][0]for (x,y),r in zip(G,AP))==0 for i in range(32)for m in range(6))
R=local_values(AP,U)
R_fail=[]
for j,T in enumerate(R):
 x=OR([z for pp in T for z in pp]);R_fail.append(x);add(-x,-ctr(V[j],ru-3))
 for k,pair in enumerate(T):
  for z in pair:add(-z,-V[j][k])
add(ctr(R_fail,11))
# K5 exact width12 excludes any K6 node with all incident balances zero.
for k in range(6):add(ctr([R_fail[j]for j,(x,y) in enumerate(G)if x==k or y==k],2))
for m in range(2,64,2):
 L=[(j,int(not (m>>x&1)))for j,(x,y)in enumerate(G)if bool(m>>x&1)!=bool(m>>y&1)]
 for k in range(K):
  p=OR([R[j][k][i]for j,i in L]);q=OR([R[j][k][1-i]for j,i in L]);add(-p,q);add(-q,p)
# Exact polar local A. Both real forms lie in quotient ann(T).
assert all(dot(q,c)==O for q in PA for c in S)
PP=local_values(PA,V)
P_fail=[];PF={}
for i,(j,l) in I.items():
 x=OR([z for t in (j,l)for pp in PP[t]for z in pp]);P_fail.append(x);PF[i]=x;add(-x,-ctr(U[i],rv-3))
 for k in range(K):
  for t in (j,l):
   for z in PP[t][k]:add(-z,-U[i][k])
 big=ctr(U[i],rv-4)
 modes=[var()for _ in range(4)]
 add(-x,-big,*modes)
 for k in range(K):
  for z in PP[j][k]:add(-modes[0],-z)
  for z in PP[l][k]:add(-modes[1],-z)
  for t,w in zip(modes[2:],(1,-1)):
   for y,z in zip(PP[j][k],PP[l][k][::w]):add(-t,-y,z);add(-t,y,-z)
add(ctr(P_fail,4))
PPk=list(zip(*ker(list(zip(*PA)))));assert len(PPk)==24 and len(PPk[0])==3
ps=set()
for x,y in combinations(PPk,2):
 z=cross(x,y)
 if z==(O,O,O):continue
 sig=tuple(sign(dot(z,r))for r in PPk)
 if next(v for v in sig if v)<0:sig=tuple(-x for x in sig)
 ps.add(sig)
assert len(ps)==28
for T in sorted(ps):
 for k in range(K):
  x=OR([PP[j][k][int(t<0)]for j,t in enumerate(T)if t])
  y=OR([PP[j][k][int(t>0)]for j,t in enumerate(T)if t])
  add(-x,y);add(-y,x)
# Stress signs couple to every native target, not only that stress's
# owning target. Also the two shores have mutual null product.
def dependency_gates(T,other,contrary_rank):
 for r in T:
  pp=[p for p,n in r];nn=[n for p,n in r]
  z=OR(pp+nn);add(-z,ctr(pp,2));add(-z,ctr(nn,2))
  if contrary_rank==8:add(-z,ctr(pp+nn,5))
  for y in other:
   p=OR([AND([x,t])for x,t in zip(pp,y)])
   n=OR([AND([x,t])for x,t in zip(nn,y)])
   add(-p,n);add(-n,p)
dependency_gates(R,V,rv)
dependency_gates(PP,U,ru)
for X in R:
 for Y in PP:
  pos=[];neg0=[]
  for (xp,xn),(yp,yn) in zip(X,Y):
   pos.append(AND([xp,yp]));pos.append(AND([xn,yn]))
   neg0.append(AND([xp,yn]));neg0.append(AND([xn,yp]))
  p,n=OR(pos),OR(neg0);add(-p,n);add(-n,p)
# Use one COMMON H3 physical action on primal and polar.
# 11 primal fails include a pair on one of 12 pentagons; each
# primal vertex belongs to two. Every four pent fail block set
# contains an adjacent pair by exact finite verification.
from reflection_search import G as HG
pent=sorted(I)
assert len(HG)==120 and len(pent)==12 and set(pent)=={i for i,f in enumerate(D['facets'])if len(f)==5}
assert all(sum(S[i][j]==O for i in pent)==2 for j in range(30))
p0=sorted({tuple(x)for i in pent for x in combinations(D['facets'][i],2)})
p1={t for t in combinations(pent,2)if any(S[t[0]][j]==S[t[1]][j]==O for j in range(30))}
assert len(p0)==120 and len(p1)==30 and all(any(t in p1 for t in combinations(Y,2))for Y in combinations(pent,4))
ZH=set(p0);ZQ=set(p1)
J=set()
for X in p0:
 for Y in p1:
  orbit={ (tuple(sorted(g[32+x]for x in X)),tuple(sorted(g[y]for y in Y))) for g in HG }
  assert all(x in ZH and y in ZQ for x,y in orbit)
  J.add(min(orbit))
assert len(J)==34 and {x for x,y in J}=={(0,7),(0,8)}
add(*(AND([R_fail[x]for x in X]+[PF[y]for y in Y])for X,Y in sorted(J)))
print('joint H3 physical failure-quartet reps',len(J),flush=True)
with open(a.out,'w')as f:
 print('p cnf',n,len(F),file=f)
 for q in F:print(*q,0,file=f)
print('whole original support minimal, ranks',ru,rv,'vars/clauses',n,len(F),flush=True)

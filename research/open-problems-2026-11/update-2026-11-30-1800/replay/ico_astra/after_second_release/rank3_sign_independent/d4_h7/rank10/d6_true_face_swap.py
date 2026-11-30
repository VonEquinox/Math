#!/usr/bin/env python3
"""Explicit physical original target-to-shape embedding; no abstract face guessing."""
import argparse,json
from pathlib import Path
d=argparse.ArgumentParser();d.add_argument('supports');d.add_argument('case',type=int);d.add_argument('slack');d.add_argument('output');d.add_argument('--physical-root',action='store_true');d.add_argument('--unknown-rank',action='store_true');d.add_argument('--kind',type=int,choices=(5,6),default=5);a=d.parse_args()
L=list(map(int,Path(a.supports).read_text().splitlines()[a.case].split()));N,*C=L;assert N==len(C)
S=json.loads(Path(a.slack).read_text())['S'];assert len(S)==32 and all(len(s)==30 for s in S)
K=11;mark=[4,8,9,10] if a.kind==5 else [4,5,9,10];di=((1<<mark[0])|(1<<mark[3]),(1<<mark[1])|(1<<mark[2]));M=31 if a.kind==5 else 63
D=[];V=0
def var():
 global V;V+=1;return V
one=var();D.append((one,))
def add(*a):
 if one in a:return
 D.append(tuple(x for x in a if x!=-one))
def thunk(L,k):
 A=[one]+[-one]*k
 for x in L:
  B=[one]
  for s in range(1,k+1):
   u,v=A[s],A[s-1]
   if v==-one:y=-one
   elif u==-one and v==one:y=x
   else:
    y=var();add(-u,y);add(-x,-v,y);add(-y,u,x);add(-y,u,v)
   B.append(y)
  A=B
 return A
def atmost(L,k):
 if len(L)>k:add(-thunk(L,k+1)[k+1])
def at_least(L,k):add(thunk(L,k)[k])
def onehot(L):add(*L);atmost(L,1)
Q=[[var()for k in range(N)]for j in range(30)]
T=[[var()for i in range(K)]for f in range(32)]
U=[var()for k in range(N)]
for l in Q:onehot(l)
for k in range(N):
 z=[Q[j][k]for j in range(30)];atmost(z,1);add(-U[k],*z)
 for i in z:add(-i,U[k])
for f in range(32):
 r=T[f];atmost(r,5);add(*r)
 for t in range(16):
  if t.bit_count() in (0,1,4) or (t.bit_count()==2 and t not in (6,9)):continue
  # t describes the marked row's ZERO mask.
  add(*(r[i]if t>>j&1 else -r[i]for j,i in enumerate(mark)))
 for j in range(30):
  p=S[f][j]!=[0,0]
  for k,m in enumerate(C):
   X=[r[i]for i in range(K)if m>>i&1]
   if p:add(-Q[j][k],*X)
   else:
    for x in X:add(-Q[j][k],-x)
if a.physical_root:
 # H3 is vertex transitive. The smallest selected raw-support option
 # may be put at physical native vertex 0 without losing an actual embedding.
 for j in range(1,30):
  for q in range(N):
   for p in range(q):add(-Q[0][q],-Q[j][p])
s=lambda m:m.bit_count()<=3 and (a.unknown_rank or all(m&x!=x for x in di))
at_least([U[i]for i,m in enumerate(C)if s(m)],11)
for i in range(K):at_least([U[k]for k,m in enumerate(C)if m>>i&1],2)
for x in di:at_least([U[k]for k,m in enumerate(C)if m&x],4)
P=[i for i,m in enumerate(C)if not(m&M)]
atmost([U[k]for k in P],6 if a.kind==5 else 2);atmost([U[k]for k in P if C[k].bit_count()<=3],5 if a.kind==5 else 2)
E={}
for i,m in enumerate(C):
 p=m&~M
 if p.bit_count()==3:E.setdefault(p,[]).append(i)
for m,J in E.items():
 atmost([U[i]for i in J],5 if a.kind==5 else 6)
 if m in C:
  k=C.index(m)
  for i in J:
   if i!=k:add(-U[i],-U[k])

if a.kind==6:
 # All original D-axis double slots remain within {0,1,2,3} in
 # every recompact relabeling. The actual grouping may have changed.
 selectors=[];pairs=[]
 budget=21
 # Exactly one of these marked orientations suffices; other group may
 # coincide in an opposed primitive two-slot ray, never in a longer ray.
 for x in (3,5,6,9,10,12):
  y=15^x;t=var();selectors.append(t);pairs.append((x,y,t))
  Z=[U[k]for k,m in enumerate(C)if m&x]
  if len(Z)>budget:add(-t,-thunk(Z,budget+1)[budget+1])
  for k,m in enumerate(C):
   if m&x==x or (m&y==y and m!=y):add(-t,-U[k])
 add(*selectors)


if a.kind==6:
 from itertools import combinations
 G=[[[var()for k in range(9)]for f in range(32)]for side in range(2)]
 for x,y,t in pairs:
  for M0,H in zip((x,y),G):
   I=[k for k in range(K)if not(M0>>k&1)]
   assert len(I)==9
   for f in range(32):
    for h,k in enumerate(I):
     add(-t,-H[f][h],T[f][k]);add(-t,H[f][h],-T[f][k])
 for H in G:
  for l in H:add(*l)
  for m in (1,2):
   for P in combinations(range(9),m):
    U0=[]
    for l in H:
     r=[l[x]for x in range(9)if x not in P];t=var()
     for v in r:add(-v,t)
     add(-t,*r);U0.append(-t)
    atmost(U0,m)

outargs=a
if outargs.kind==6:
 
 # Existing options are an overcover. Only selected primitive supports and
 # exact same-direction swaps of selected supports may impose physical faces.
 from itertools import combinations
 from gale_full_vertex_space import ker
 from refined_cnf import sign as qsign
 orig_cols=[sum(1<<f for f in range(32)if S[f][j]==[0,0])for j in range(30)]
 faces={0,*[1<<i for i in range(32)],*orig_cols}
 for p,q in combinations(orig_cols,2):
  m=p&q
  if m.bit_count()==2:faces.add(m)
 assert len(faces)==123 and all(m.bit_count() in (0,1,2,4)for m in faces)
 faces=sorted(faces)
 def orf(L):
  if not L:return -one
  if len(L)==1:return L[0]
  t=var();add(-t,*L)
  for x in L:add(-x,t)
  return t
 Rcn={}
 def rc(i,m):
  if (i,m)not in Rcn:Rcn[i,m]=orf([T[i][k]for k in range(11)if m>>k&1])
  return Rcn[i,m]
 def facegate(m,cla):
  # Enforce an exact exposed-face zero mask under one of the enabling
  # literals; its inverse support is reified from actual physical raw entries.
  sel=[var()for f in faces]
  add(*cla,*sel)
  for f,x in zip(faces,sel):
   for i in range(32):
    y=rc(i,m);add(-x,-y if f>>i&1 else y)
 pmods=[]
 sw={}
 for x,y,t in pairs:
  A0=[i for i in range(4)if x>>i&1];B0=[i for i in range(4)if y>>i&1]
  opp,same=var(),var()
  add(-t,opp,same);add(-opp,t);add(-same,t);add(-opp,-same)
  pmods.extend([(A0,x,t,1),(B0,y,same,1),(B0,y,opp,-1)])
  facegate(y,[-opp])
  for g,p in [(t,x),(same,y)]:
   for h,c in enumerate(C):
    if c&p==p:add(-g,-U[h])
    elif c&p:
     m=c^p
     if m not in sw:sw[m]=[]
     sw[m].append((g,U[h]))
 # Reuse a single actual support-face truth per swapped support, not per chart role.
 for m,L in sorted(sw.items()):
  v=var()
  for g,h in L:add(-g,-h,v)
  facegate(m,[-v])
 for j in range(30):
  W=[i for i in range(32)if orig_cols[j]>>i&1]
  K0=ker(list(zip(*[[tuple(x)for x in S[i]]for i in W])))
  assert len(K0)==1
  q=K0[0];plus=[i for i,v in zip(W,q)if qsign(v)>0];minus=[i for i,v in zip(W,q)if qsign(v)<0]
  assert plus and minus
  r=[(orf([T[i][u]for i in plus]),orf([T[i][u]for i in minus]))for u in range(11)]
  v=orf([Q[j][h]for h,c in enumerate(C)if c.bit_count()==4])
  for p,n in r:add(-v,-p,n);add(-v,p,-n)
  for (i,k),m,g,sig in pmods:
   H=orf([Q[j][h]for h,c in enumerate(C)if c&m])
   for l in (i,k):
    a,b=r[l];add(-g,-H,-a,b);add(-g,-H,a,-b)
   a,b=r[i];p,n=r[k]
   if sig<0:p,n=n,p
   add(-g,-a,b,p,-n);add(-g,a,-b,-p,n)
   add(-g,a,b,-p,n);add(-g,a,b,p,-n)
   add(-g,p,n,-a,b);add(-g,p,n,a,-b)
  P0=[r[4][0],r[10][0],r[5][1],r[9][1]];N0=[r[4][1],r[10][1],r[5][0],r[9][0]]
  for p,n in zip(P0,N0):add(-p,n,*N0);add(-n,p,*P0)
 # Real 2+3 split and mandatory cells of the second transportation across D6.
 X=1984;OM=[]
 for sr in combinations(range(6,11),2):
  if sum(x>=9 for x in sr)==1:continue
  lg=[i for i in range(6,11)if i not in sr];m=sum(1<<x for x in sr);n=X^m
  z=var();OM.append(z);P0=[[]for _ in range(6)];G0=[[]for _ in range(6)]
  for h,c in enumerate(C):
   e=c&X
   if e and(not(e&m)or not(e&n)):add(-z,-U[h]);continue
   A=[k for k,u in enumerate(sr)if e>>u&1];B=[k for k,u in enumerate(lg)if e>>u&1]
   sc={}
   for p in A:
    for q in B:
     k=3*p+q;G0[k].append(U[h])
     v=U[h]
     if len(A)==2 and len(B)==2:v=var();add(-v,U[h]);sc[p,q]=v
     P0[k].append(v)
   if sc:add(-sc[0,B[0]],-sc[1,B[1]]);add(-sc[0,B[1]],-sc[1,B[0]])
  for w in P0:add(-z,*w)
  for h,k in combinations(range(6),2):add(-z,thunk(sorted(set(G0[h]+G0[k])),2)[2])
 add(*OM)
 
if outargs.kind==6:
 
 # Include the 1020 independent exact rank-10 physical submatrix gates.
 from functools import lru_cache
 Sx=json.loads(Path(outargs.supports).with_name('rank10_gates.json').read_text())
 Y1=[[orf([Q[j][h]for h,m in enumerate(C)if m>>k&1])for k in range(11)]for j in range(30)]
 @lru_cache(None)
 def rhi(m,k):return orf([T[i][k]for i in range(32)if m>>i&1])
 @lru_cache(None)
 def chi(m,k):return orf([Y1[i][k]for i in range(30)if m>>i&1])
 for m,n in Sx:
  hit=[]
  for k in range(11):
   x,y,z= rhi(m,k),chi(n,k),var()
   add(-z,x);add(-z,y);add(z,-x,-y);hit.append(-z)
  add(-thunk(hit,2)[2])
 
with open(outargs.output,'w')as f:
 f.write(f"p cnf {V} {len(D)}\n")
 f.writelines(' '.join(map(str,t))+' 0\n'for t in D)
print(outargs.case,N,V,len(D),'physical incidence anchored',outargs.physical_root)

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
 # The assigned dictionary indices are injective (Q constraints).
 # Thus for each physical group element lex(r)<=lex(g*r) is one
 # strict comparison at the first moved index.  Every true solution
 # has an orbit-minimal labeling; no symmetry imposed on raw factors.
 from reflection_search import G
 assert len(G)==120
 pairs_lex=set()
 for gc in G:
  g=gc[32:];assert sorted(g)==list(range(30))
  q=next((u for u in range(30)if g[u]!=u),-1)
  if q>=0:pairs_lex.add((q,g[q]))
 pref={}
 for u,v in sorted(pairs_lex):
  if v not in pref:
   Z=[Q[v][0]]
   for q in Q[v][1:]:
    t=var();old=Z[-1];add(-t,old,q);add(-old,t);add(-q,t);Z.append(t)
   pref[v]=Z
  for x,y in zip(Q[u],pref[v]):add(-x,-y)
 print('native lex comparisons',len(pairs_lex),file=__import__('sys').stderr)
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
 RAW=json.loads(Path(a.supports).with_name('actual_raw_modes.json').read_text())[a.case]
 a0,b0,side3=RAW;assert (a0>0 or b0>0) and (abs(a0)|abs(b0))==15 and (abs(a0)&abs(b0))==0
 x0=max(a0,b0);y0=15^x0;ysame=(a0>0 and b0>0)
 assert side3 in (6,7,8)
 budget=21
 # Exactly one of these marked orientations suffices; other group may
 # coincide in an opposed primitive two-slot ray, never in a longer ray.
 for x in (x0,):
  y=15^x;t=var();selectors.append(t);pairs.append((x,y,t))
  Z=[U[k]for k,m in enumerate(C)if m&x]
  if len(Z)>budget:add(-t,-thunk(Z,budget+1)[budget+1])
  for k,m in enumerate(C):
   if m&x==x or (m&y==y and (m!=y or ysame)):add(-t,-U[k])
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
 # Direct exact physical face closure.  A nonzero W vector has one
 # of the 123 original exposed face masks, no giant disjunctive star
 # mode is needed.  Known actual sums alone call these clauses.
 JV=[{j for j,m in enumerate(orig_cols)if m>>i&1}for i in range(32)]
 clash=[];forced_stars=[]
 for u,v in combinations(range(32),2):
  Z=JV[u]&JV[v]
  if not Z:clash.append((u,v));continue
  assert len(Z)<=2
  if len(Z)==1:
   q=orig_cols[next(iter(Z))]
   for k in range(32):
    if k!=u and k!=v and q>>k&1:forced_stars.append(((u,v),k))
 for I in combinations(range(32),3):
  a,b,c=I
  if not (JV[a]&JV[b] and JV[a]&JV[c] and JV[b]&JV[c]):continue
  Z=JV[a]&JV[b]&JV[c]
  if not Z:clash.append(I);continue
  assert len(Z)==1
  if any(len(JV[u]&JV[v])==1 for u,v in combinations(I,2)):continue
  q=orig_cols[next(iter(Z))]
  for k in range(32):
   if k not in I and q>>k&1:forced_stars.append((I,k))
 def facegate(m,cla):
  vals=[rc(i,m)for i in range(32)]
  add(*cla,-thunk([-x for x in vals],5)[5])
  for I in clash:add(*cla,*(vals[i]for i in I))
  for I,k in forced_stars:add(*cla,*(vals[i]for i in I),-vals[k])
 print('direct exposed-face clauses',len(clash),len(forced_stars),file=__import__('sys').stderr)
 # The two true raw D pairs stay on their same projective axis under
 # shear; marks 4,5,9,10 are not touched. Among posttransport witnesses
 # in the fixed signed chart take minimum support before primitive choice.
 for x,y,t in pairs:
  for m in (x,y):
   a,b=[k for k in range(4)if m>>k&1]
   add(-t,*[-orf([-T[f][a],T[f][b]])for f in range(32)])
   add(-t,*[-orf([-T[f][b],T[f][a]])for f in range(32)])
 pmods=[]
 sw={}
 for x,y,t in pairs:
  A0=[i for i in range(4)if x>>i&1];B0=[i for i in range(4)if y>>i&1]
  opp,same=var(),var()
  add(-t,opp,same);add(-opp,t);add(-same,t);add(-opp,-same)
  add(same if ysame else opp)
  if ysame:
   L=[U[k]for k,m in enumerate(C)if m&y]
   if len(L)>21:add(-thunk(L,22)[22])
  pmods.extend([(A0,x,t,1),(B0,y,same,1),(B0,y,opp,-1)])
  facegate(y,[-opp])
  for g,p in [(t,x),(same,y)]:
   for h,c in enumerate(C):
    if c&p==p:add(-g,-U[h])
    elif c&p:
     m=c^p
     if m not in sw:sw[m]=[]
     sw[m].append((g,U[h]))
 # Exact four-dimensional cofactor atlas.  Work with original slack
 # columns as a W-basis.  A real switch difference is in W and its
 # CLOSED physical sign cone has a nonzero extreme ray.
 from itertools import combinations
 from functools import reduce
 from construct_ico import O as qO, add as qa, mul as qm, neg as qn, dot as qd
 def det3(R):
  a,b,c=R
  return qa(subq(qm(a[0],subq(qm(b[1],c[2]),qm(b[2],c[1]))),qm(a[1],subq(qm(b[0],c[2]),qm(b[2],c[0])))),qm(a[2],subq(qm(b[0],c[1]),qm(b[1],c[0]))))
 def subq(x,y):return qa(x,qn(y))
 # Choose any exact independent four slack columns in their physical order.
 from gale_full_vertex_space import ref
 J=[]
 for j in range(30):
  X=[[*[tuple(row[i])for i in J],tuple(row[j])]for row in S]
  if len(ref(X)[0])>len(J):J.append(j)
  if len(J)==4:break
 assert len(J)==4
 W0=[[tuple(s[j])for j in J]for s in S]
 rays=set()
 for I in combinations(range(32),3):
  X=[W0[i]for i in I]
  cof=tuple((qn if j&1 else lambda a:a)(det3([[v for k,v in enumerate(x)if k!=j]for x in X]))for j in range(4))
  if not any(v!=qO for v in cof):continue
  sig=[qsign(qd(cof,r))for r in W0]
  p=sum(1<<f for f,v in enumerate(sig)if v>0);n=sum(1<<f for f,v in enumerate(sig)if v<0)
  if not p|n:raise AssertionError((cof,J))
  rays.update([(p,n),(n,p)])
 eligible={}
 for p,n in rays:
  A0=sum(1<<j for j,w in enumerate(orig_cols)if not w&n)
  B0=sum(1<<j for j,w in enumerate(orig_cols)if not w&p)
  if A0.bit_count()>=2 and B0.bit_count()>=2:eligible[p,n]=A0,B0
 for (a,b),m,g,sg in pmods:
  if sg!=1:continue
  O1=[]
  for p,n in sorted(eligible):
   x=var();O1.append(x);add(-x,g)
   for f in range(32):
    if p>>f&1:add(-x,T[f][b])
    if n>>f&1:add(-x,T[f][a])
  add(-g,*O1)
 print('signed W extreme-switch rays',len(rays),'eligible both banks',len(eligible),file=__import__('sys').stderr)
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
 
 # Augmented graph for the REAL marked parallelogram. Values of T0
 # themselves may be negative; its only two used sums are actual Z4,Z5.
 def add_augmented_graph_choices(C,U):
  from itertools import combinations,product
  from functools import lru_cache
  from collections import defaultdict
  ext=1984
  graph_ids=list(range(318));quota=[8-g.bit_count()if g<255 else 6-(g-255).bit_count()for g in graph_ids]
  cho=[]
  for third in (side3,):
   P=[9,10]+([]if third<0 else [third])
   Q=[k for k in (6,7,8)if k!=third]
   pe=sum(1<<t for t in P);qe=ext^pe
   nr,nc=len(P),len(Q)+1
   edges=[(i,j)for i in range(nr)for j in range(1,nc)]+[(0,0),(1,0)]
   assert len(edges)==8
   H=defaultdict(int)
   for g in graph_ids:
    base=g>=255; id0=g-255 if base else g; E=edges[:6]if base else edges
    N0=[sum(1<<j for j in range(nc)if any(id0>>k&1 and a==i and b==j for k,(a,b)in enumerate(E))) for i in range(nr)]
    for w in range(1,1<<nr):
     v=0
     for i,x in enumerate(N0):
      if w>>i&1:v|=x
     H[base,w,v]|=1<<g
   @lru_cache(None)
   def states(c):
    act=[k for k in P+Q if c>>k&1]
    if act and (not c&pe or not c&qe):return None
    inn=[i for i in (4,5)if c>>i&1]
    real=[*act,*inn]
    if not real:return (0,)
    pivot=act[0]if act else None
    free=[k for k in real if k!=pivot];d=len(free)
    assert 1<=d<=3
    F0={k:tuple(int(i==j)for i in range(d))for j,k in enumerate(free)}
    if pivot is not None:
     F0[pivot]=tuple(0 if k in inn else (1 if bool(pe>>k&1)!=bool(pe>>pivot&1) else -1) for k in free)
    Z=(0,)*d
    plus=lambda a,b:tuple(x+y for x,y in zip(a,b))
    sub=lambda a,b:tuple(x-y for x,y in zip(a,b))
    old_r=[F0.get(k,Z)for k in P];old_t=[Z]+[F0.get(k,Z)for k in Q]
    r=old_r[:];t=old_t[:]
    for j,k in enumerate((4,5)):
     c0=F0.get(k,Z)
     r[j]=plus(r[j],c0);t[0]=plus(t[0],c0)
    def sum_vec(L):
     r0=Z
     for x in L:r0=plus(r0,x)
     return r0
    LR=[sum_vec([r[i]for i in range(nr)if w>>i&1])for w in range(1<<nr)]
    LT=[sum_vec([t[i]for i in range(nc)if w>>i&1])for w in range(1<<nc)]
    OR=[sum_vec([old_r[i]for i in range(nr)if w>>i&1])for w in range(1<<nr)]
    OT=[sum_vec([old_t[i]for i in range(nc)if w>>i&1])for w in range(1<<nc)]
    forms=defaultdict(int)
    for (base,u,v),g in H.items():
     z=sub(OR[u] if base else LR[u],OT[v] if base else LT[v]);assert all(-1<=x<=1 for x in z)
     if max(z)>0:forms[z]|=g
    dot=lambda a,b:sum(x*y for x,y in zip(a,b))
    R=set()
    for param in product(range(1,7),repeat=d):
     if pivot is not None and dot(F0[pivot],param)<=0:continue
     u=0
     for z,g in forms.items():
      if dot(z,param)>0:u|=g
     R.add(u)
    assert R
    # Retain inclusion-maximal blocked graphs; enlarged block sets never
    # exclude a true factor. Every strictly blocked graph remains blocked.
    M=[]
    for m in sorted(R,key=lambda x:-x.bit_count()):
     if not any(m&~v==0 for v in M):M.append(m)
    return tuple(M)
   opts=[states(m&(ext|48))for m in C]
   if sum(x is not None for x in opts)<30:continue
   poss=[0 if x is None else __import__('functools').reduce(int.__or__,x,0)for x in opts]
   if any(sum((m>>g)&1 for m in poss)<k for g,k in zip(graph_ids,quota)):continue
   z=var();cho.append(z)
   C0=[]
   for h,S in enumerate(opts):
    if S is None:add(-z,-U[h]);C0.append([]);continue
    if len(S)==1:C0.append([(U[h],S[0])]);continue
    W=[var()for s in S];add(-z,-U[h],*W);atmost(W,1)
    for x in W:add(-x,z);add(-x,U[h])
    C0.append(list(zip(W,S)))
   # Gauges on the residual-identical D axes imply one margin state
   # across every actual switched version of the same 4/3-axis circuit.
   # Optional masks need not themselves correspond to physical rays at all.
   ci={m:h for h,m in enumerate(C)}
   def tied_twins(mask,weights):
    for h,m in enumerate(C):
     if any((m&p).bit_count()!=1 for p,_ in weights):continue
     hh=ci.get(m^mask,-1)
     if hh<=h or not C0[h] or not C0[hh]:continue
     assert tuple(q for x,q in C0[h])==tuple(q for x,q in C0[hh])
     if len(C0[h])==1:continue
     E=[-z,-U[h],-U[hh],*[-v for _,v in weights]]
     for (a,_),(b,_) in zip(C0[h],C0[hh]):
      add(*E,-a,b);add(*E,a,-b)
   same=[(m,q)for _,m,q,sg in pmods if sg==1]
   for m,q in same:tied_twins(m,[(m,q)])
   for (m,q),(n,r) in combinations(same,2):
    if m&n==0:tied_twins(m^n,[(m,q),(n,r)])
   M={}
   for g,k in zip(graph_ids,quota):
    W=tuple(sorted(s for v in C0 for s,m in v if m>>g&1))
    M[W]=max(k,M.get(W,0))
   for W,k in M.items():add(-z,*W)if k==1 else add(-z,thunk(W,k)[k])
  add(*cho)
  print('shared original+augmented physical graph modes',len(cho),file=__import__('sys').stderr)
 add_augmented_graph_choices(C,U)
 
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
 

if outargs.kind==6:
 # Every actual failure value A_j Z_k has one common sign in every
 # K6 cut, and the transported factor itself still has >=11 failures.
 GRAPH=json.loads(Path(outargs.supports).with_name('k6Native.json').read_text())['edge']
 assert sorted(map(tuple,GRAPH))==sorted((u,v)for u in range(6)for v in range(6)if u!=v)
 sf=[sum(x==[0,0]for x in R)==3 for R in S]
 A=[[int(sf[i])*2-1 if S[i][j]==[0,0]else 0 for i in range(32)]for j in range(30)]
 assert all(r.count(1)==r.count(-1)==2 for r in A)
 assert all(sum(((u==p)-(v==p))*r[i]for (u,v),r in zip(GRAPH,A))==0 for p in range(6)for i in range(32))
 Fsg=[[[var(),var()]for k in range(11)]for j in range(30)]
 for j,r in enumerate(A):
  crossing=set()
  for k in range(11):
   plus,minus=Fsg[j][k]
   l=orf([T[i][k]for i in range(32)if r[i]==1])
   rr=orf([T[i][k]for i in range(32)if r[i]==-1])
   add(-plus,-minus);add(-plus,l);add(-minus,rr)
   add(-l,rr,plus);add(-rr,l,minus)
  active=orf([q for p in Fsg[j]for q in p])
  for h,m in enumerate(C):
   if m.bit_count()==4:add(-Q[j][h],-active)
   else:
    for k,pair in enumerate(Fsg[j]):
     if m>>k&1:
      for q in pair:add(-Q[j][h],-q)
 at_least([orf([q for p in L for q in p])for L in Fsg],11)
 for A0,m,z,orient in pmods:
  k,l=A0
  for Z in Fsg:
   for a,b in zip(Z[k],Z[l][::orient]):
    add(-z,-a,b);add(-z,a,-b)
 for Z in Fsg:
  # A_j Z_4 + A_j Z_10 - A_j Z_5 - A_j Z_9 = 0.
  part=[Z[k][i]for k,i in [(4,0),(10,0),(5,1),(9,1)]]
  other=[Z[k][1-i]for k,i in [(4,0),(10,0),(5,1),(9,1)]]
  for a in part:add(-a,*other)
  for a in other:add(-a,*part)
 # Only chosen H3-labelled shape masks are true; do not use all C.
 for r in Fsg:
  pp=[p for p,n in r];nn=[n for p,n in r]
  aa=orf(pp+nn);add(-aa,thunk(pp,2)[2]);add(-aa,thunk(nn,2)[2])
  for h,c in enumerate(C):
   x=orf([t for k,t in enumerate(pp)if c>>k&1])
   y=orf([t for k,t in enumerate(nn)if c>>k&1])
   add(-U[h],-x,y);add(-U[h],-y,x)
 for w in range(2,64,2):
  I=[(j,int(not(w>>u&1)))for j,(u,v)in enumerate(GRAPH)if bool(w>>u&1)!=bool(w>>v&1)]
  for k in range(11):
   L=[Fsg[j][k][u]for j,u in I];R0=[Fsg[j][k][1-u]for j,u in I]
   lp=orf(L);rn=orf(R0);add(-lp,rn);add(-rn,lp)
 

if outargs.kind==6:
 # Two independently valid actual positive primitive gauges on ONE
 # physical raw generator family. Their common local stress is fixed.
 J=json.loads(Path(outargs.supports).with_name('gauge_second.json').read_text())[outargs.case]
 DA,C2=J
 DB=next(e for e in di if e!=DA)
 assert DA in di and all(m&DA!=DA for m in C) and all(m&DB!=DB for m in C2)
 # A four-mark rank3 configuration has any three marks independent.
 # If the direct shifted support has two marks at size3 or three at
 # size4, it already is a primitive: no further support can vanish.
 M0=DA|DB
 def reach(a,b):
  if a&DB!=DB:return a==b
  if b&~(a|DA) or not b&DA&~a:return False
  strict=a.bit_count()<=3 or (a&M0).bit_count()>=3
  return not strict or (((a&~DB)|DA)&~b)==0
 NN={i:[k for k,b in enumerate(C2)if reach(a,b)]for i,a in enumerate(C)}
 Q2=[]
 for j in range(30):
  F0=orf([v for p in Fsg[j]for v in p])
  direct=[[]for m in C2];changed=[[]for m in C2]
  for h,m in enumerate(C):
   x=Q[j][h]
   opts=NN[h]
   if m&DB!=DB:
    if opts:
     assert len(opts)==1 and C2[opts[0]]==m
     direct[opts[0]].append(x)
    else:add(-x)
    continue
   vs=[var()for _ in opts];add(-x,*vs);atmost(vs,1)
   for t,k in zip(vs,opts):add(-t,x);changed[k].append(t)
  q2=[]
  for h,m in enumerate(C2):
   w=orf(changed[h])
   q2.append(orf([w,*direct[h]]))
   if w==-one:continue
   if m.bit_count()>3:add(-w,-F0)
   for f in range(32):
    H=[T[f][k]for k in range(11)if m>>k&1]
    if S[f][j]==[0,0]:
     for x in H:add(-w,-x)
    else:add(-w,*H)
  Q2.append(q2)
 U2=[orf([Q2[j][h]for j in range(30)])for h in range(len(C2))]
 for h in range(len(C2)):atmost([Q2[j][h]for j in range(30)],1)
 for k in range(11):at_least([U2[i]for i,m in enumerate(C2)if m>>k&1],2)
 for x,y,t in pairs:
  L=[U2[i]for i,m in enumerate(C2)if m&x]
  if len(L)>21:add(-t,-thunk(L,22)[22])
  for i,m in enumerate(C2):
   if m&x==x or (m&y==y and (m!=y or ysame)):add(-t,-U2[i])
  if ysame:
   L=[U2[i]for i,m in enumerate(C2)if m&y]
   if len(L)>21:add(-thunk(L,22)[22])
 for r in Fsg:
  p=[t[0]for t in r];n=[t[1]for t in r]
  for h,m in enumerate(C2):
   a=orf([p[k]for k in range(11)if m>>k&1]);b=orf([n[k]for k in range(11)if m>>k&1])
   add(-U2[h],-a,b);add(-U2[h],-b,a)
 print('paired actual primitive gauges',DA,DB,len(C),len(C2),file=__import__('sys').stderr)

if outargs.kind==6:
 # Real native calibration of a same-oriented D bank, if enough
 # complete chord switches are forced by at most N-30 omissions.
 A0=json.loads(Path(outargs.supports).with_name('primal_oriented_centres.json').read_text())
 cent,orb=A0['center'],A0['H3']
 cal=[]
 for M0 in (x0,y0):
  if M0==y0 and not ysame:continue
  p,q=[k for k in range(4)if M0>>k&1]
  sides=[]
  minc=0
  for W,WU,WW in ((C,U,Q),(C2,U2,Q2)):
   allowed={m for m in W if m&x0!=x0 and (m&y0!=y0 or (not ysame and m==y0))}
   mp={m:i for i,m in enumerate(W)}
   twin=[(mp[m],mp[m^M0])for m in allowed if m>>p&1 and m^M0 in allowed]
   minc=max(minc,len(twin)-(len(allowed)-30))
   sides.append((W,WU,WW,twin))
  if minc<3:continue
  cal.append((p,q,minc,sides))
 if cal:
  assert not outargs.physical_root  # Main physical min-Q anchor would be incompatible.
  from reflection_search import G
  def key(w,g=tuple(range(30))):return tuple(sorted((g[i],g[j])for i,j in enumerate(w)if j>=0))
  keys={key(X['w']):i for i,X in enumerate(cent)};assert len(keys)==len(cent)
  choices=[];optd=[]
  for gi,(p,q,mm,sides) in enumerate(cal):
   opt=[]
   for i,X in enumerate(cent):
    if X['n']<mm or (gi==0 and i!=min(orb[i])):continue
    v0=var();opt.append(v0);optd.append((v0,i))
    for f,x in enumerate(X['s']):
     if x>0:add(-v0,T[f][p])
     if x<0:add(-v0,T[f][q])
     if x==0:add(-v0,-T[f][p],T[f][q]);add(-v0,T[f][p],-T[f][q])
    for W,WU,WW,twin in sides:
     for h,m in enumerate(W):
      bank=0 if m>>p&1 else 1 if m>>q&1 else -1
      if bank<0:continue
      for j in range(30):
       if not X['F'][bank]>>j&1:add(-v0,-WW[j][h])
     for h,g in twin:
      for j,z0 in enumerate(X['w']):
       add(-v0,-WW[j][h],-WU[g],WW[z0][g]if z0>=0 else -one)
   onehot(opt);choices.append(optd);optd=[]
  if len(choices)==2:
   for a,i in choices[0]:
    inv=[g[32:]for g in G if key(cent[i]['w'],g[32:])==key(cent[i]['w'])]
    for b,j in choices[1]:
     if j!=min(keys[key(cent[j]['w'],g)]for g in inv):add(-a,-b)
 print('actual primal same-axis center calibration',[(p,q,n)for p,q,n,_ in cal],file=__import__('sys').stderr)
with open(outargs.output,'w')as f:
 f.write(f"p cnf {V} {len(D)}\n")
 f.writelines(' '.join(map(str,t))+' 0\n'for t in D)
print(outargs.case,N,V,len(D),'physical incidence anchored',outargs.physical_root)

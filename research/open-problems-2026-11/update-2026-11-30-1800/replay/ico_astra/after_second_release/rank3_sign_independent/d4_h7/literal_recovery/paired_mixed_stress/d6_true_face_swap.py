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
 def add_augmented_graph_choices(C,U,emit_primary=True):
  from itertools import combinations,product
  from functools import lru_cache
  from collections import defaultdict
  ext=1984
  graph_ids=list(range(318));quota=[8-g.bit_count()if g<255 else 6-(g-255).bit_count()for g in graph_ids]
  cho=[];all_states=[]
  for third in (side3,):
   P=[9,10]+([]if third<0 else [third])
   Q=[k for k in (6,7,8)if k!=third]
   pe=sum(1<<t for t in P);qe=ext^pe
   nr,nc=len(P),len(Q)+1
   edges=[(i,j)for i in range(nr)for j in range(1,nc)]+[(0,0),(1,0)]
   assert len(edges)==8
   H=defaultdict(int);H_old={}
   for g in graph_ids:
    base=g>=255; id0=g-255 if base else g; E=edges[:6]if base else edges
    N0=[sum(1<<j for j in range(nc)if any(id0>>k&1 and a==i and b==j for k,(a,b)in enumerate(E))) for i in range(nr)]
    if base:H_old[g]=[]
    for w in range(1,1<<nr):
     v=0
     for i,x in enumerate(N0):
      if w>>i&1:v|=x
     H[base,w,v]|=1<<g
     if base:H_old[g].append((w,v))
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
    minus=lambda r:tuple(-e for e in r)
    def retain(z,mask):
     assert all(-2<=x<=2 for x in z)
     if max(z)>0:forms[z]|=mask
    for (base,u,v),g in H.items():
     if base:continue
     retain(sub(LR[u],LT[v]),g)
    # Whole nonnegative delta gauge interval.  Augmented margins
    # invariant under this move; ordinary six-edge graph robust test.
    for g,R0 in H_old.items():
     low=[minus(F0.get(4,Z)),minus(F0.get(10,Z))]
     high=[F0.get(5,Z),F0.get(9,Z)]
     for u,v in R0:
      y=sub(OR[u],OT[v]);a=u&3
      if a==1:low.append(y)
      elif a==2:high.append(minus(y))
      else:retain(y,1<<g)
     for x in low:
      for y in high:retain(sub(x,y),1<<g)
    # Use actual (d-1)-minor magnitudes rather than worst-case bound.
    # Any real point's strict positive forms survive in a full open
    # chamber, and the sum of d independent integer rays is interior.
    normals=set(forms)|{tuple(int(i==j)for i in range(d))for j in range(d)}
    if pivot is not None:normals.add(F0[pivot])
    bd=1
    if d==2:bd=max(abs(x)for z in normals for x in z)
    if d==3:bd=max(abs(a[i]*b[j]-a[j]*b[i])for a,b in combinations(normals,2)for i,j in ((0,1),(0,2),(1,2)))
    assert 1<=bd<=8
    dot=lambda a,b:sum(x*y for x,y in zip(a,b))
    R=set()
    for param in product(range(1,d*bd+1),repeat=d):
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
   all_states.append((C0,tuple(graph_ids),tuple(quota)))
   if not emit_primary:continue
   M={}
   for g,k in zip(graph_ids,quota):
    W=tuple(sorted(s for v in C0 for s,m in v if m>>g&1))
    M[W]=max(k,M.get(W,0))
   for W,k in M.items():add(-z,*W)if k==1 else add(-z,thunk(W,k)[k])
  add(*cho)
  print('shared original+augmented physical graph modes',len(cho),file=__import__('sys').stderr)
  assert len(all_states)<=1
  return all_states[0] if all_states else None
 GA=add_augmented_graph_choices(C,U)
 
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
 # Exact signed mixed raw/stress linear relations.  Unlike an
 # independent sign cut on AU alone, these terms retain the ACTUAL
 # nonnegative physical raw factor entries in the same equality.
 from itertools import combinations,product
 modes=[]
 for s in (2,3):
  for I in combinations(range(30),s):
   for eps in product((1,-1),repeat=s-1):
    v=(1,*eps)
    C0=[sum(k*A[j][f]for j,k in zip(I,v))for f in range(32)]
    if sum(bool(x)for x in C0)>6:continue
    modes.append((I,v,C0))
 reserve={}
 def rel_or(L):
  tt=tuple(sorted(set(L)))
  if tt not in reserve:reserve[tt]=orf(tt)
  return reserve[tt]
 for I,v,C0 in modes:
  cp=[f for f,x in enumerate(C0)if x<0]
  cn=[f for f,x in enumerate(C0)if x>0]
  for k in range(11):
   P=[Fsg[j][k][int(z<0)]for j,z in zip(I,v)]+[T[f][k]for f in cp]
   N=[Fsg[j][k][int(z>0)]for j,z in zip(I,v)]+[T[f][k]for f in cn]
   h,j=rel_or(P),rel_or(N);add(-h,j);add(-j,h)
 print('exact mixed native stress and raw inequalities',len(modes),file=__import__('sys').stderr)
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

 # Common physical row zero-trace matching in the two primitive gauges.
 # Both physical rectangles share this row; positivity of both genuine
 # coefficient supports forces the SAME zero vs positive trace.
 import functools
 allowedA=[i for i,m in enumerate(C)if m&x0!=x0 and (m&y0!=y0 or (not ysame and m==y0))]
 allowedB={j for j,m in enumerate(C2)if m&x0!=x0 and (m&y0!=y0 or (not ysame and m==y0))}
 FL=[(i,tuple(j for j in NN[i]if j in allowedB))for i in allowedA]
 @functools.lru_cache(None)
 def match(u,v,need):
  I=[(i,tuple(w for w in V if v>>w&1))for i,V in FL if u>>i&1]
  I.sort(key=lambda q:len(q[1]))
  if sum(bool(w)for i,w in I)<need:return False
  owner={}
  adj=dict(I)
  def find(i,seen):
   for j in adj[i]:
    if j in seen:continue
    seen.add(j);k=owner.get(j)
    if k is None or find(k,seen):
     owner[j]=i;return True
   return False
  for i,V in I:
   if V and find(i,set())and len(owner)>=need:return True
  return False
 LA=sum(1<<i for i in allowedA);LB=sum(1<<i for i in allowedB)
 sizes={}
 for m in range(1,1<<11):
  if m.bit_count()>5:continue
  Z=sum(1<<i for i,c in enumerate(C)if LA>>i&1 and not m&c)
  W=sum(1<<i for i,c in enumerate(C2)if LB>>i&1 and not m&c)
  sizes[m]={e for e in (3,5) if match(Z,W,e) and match(LA^Z,LB^W,30-e)}
 for f,r in enumerate(T):
  e=sum(z==[0,0]for z in S[f]);assert e in (3,5)
  for m,out in sizes.items():
   if e not in out:add(*(u if not m>>k&1 else -u for k,u in enumerate(r)))
 print('joint row-trace valid raw sparsities',{e:sum(e in x for x in sizes.values())for e in (3,5)},file=__import__('sys').stderr)
 from collections import defaultdict
 ARC=defaultdict(list)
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
     if j==0:ARC[h,opts[0]].append(U[h])
    else:add(-x)
    continue
   vs=[var()for _ in opts];add(-x,*vs);atmost(vs,1)
   for t,k in zip(vs,opts):add(-t,x);changed[k].append(t);ARC[h,k].append(t)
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

 GB=add_augmented_graph_choices(C2,U2,False)
 if GA is not None and GB is not None:
  TA,ga,ra=GA;TB,gb,rb=GB
  assert (ga,ra)==(gb,rb)
  cm={m:i for i,m in enumerate(C2)}
  for h,m in enumerate(C):
   k=cm.get(m,-1)
   if k<0:continue
   assert tuple(z for _,z in TA[h])==tuple(z for _,z in TB[k])
   for j in range(30):
    a,b=Q[j][h],Q2[j][k]
    add(-U[h],-U2[k],-a,b);add(-U[h],-U2[k],a,-b)
   for (x,s),(y,t)in zip(TA[h],TB[k]):
    add(-U[h],-U2[k],-x,y);add(-U[h],-U2[k],x,-y)
  from functools import lru_cache
  @lru_cache(None)
  def j_or(S):return orf(list(S))
  def j_and(S):
   if -one in S:return -one
   return -j_or(tuple(sorted({-x for x in S if x!=one})))
  O0={hk:j_or(tuple(sorted(set(L))))for hk,L in ARC.items()}
  M={}
  for g,w in zip(ga,ra):
   LA=[j_or(tuple(sorted(x for x,m in L if m>>g&1)))for L in TA]
   LB=[j_or(tuple(sorted(x for x,m in L if m>>g&1)))for L in TB]
   v=[]
   for (h,k),t in O0.items():
    if C[h]==C2[k]:q=j_and((t,LA[h])) # same certified margin ray
    else:q=j_and((t,LA[h],LB[k]))
    if q!=-one:v.append(q)
   vv=tuple(sorted(v));M[vv]=max(M.get(vv,0),w)
  for X,w in M.items():
   if len(X)<w:add()
   else:add(*X)if w==1 else at_least(X,w)
  print('joint paired-gauge BOTH-blocked graph quota distinct patterns',len(M),'with selected reach arcs',len(O0),file=__import__('sys').stderr)
 print('paired actual primitive gauges',DA,DB,len(C),len(C2),file=__import__('sys').stderr)
with open(outargs.output,'w')as f:
 f.write(f"p cnf {V} {len(D)}\n")
 f.writelines(' '.join(map(str,t))+' 0\n'for t in D)
print(outargs.case,N,V,len(D),'physical incidence anchored',outargs.physical_root)

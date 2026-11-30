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
 
 # Exact signed transportation.  All functions scoped to prevent clobbering
 # any physical golden zero constant or physical matrix name.
 def add_transport_graphs(C,U):
  from itertools import combinations
  from functools import lru_cache
  K0=11
  # The possible 2×2 transport feasibility states are determined exactly
  # by sign(r0−c0) and sign(r0−c1), with row/column totals eight.
  sgn0=lambda q:(q>0)-(q<0)
  signs={}
  for r in range(1,8):
   for c in range(1,8):signs.setdefault((sgn0(r-c),sgn0(r+c-8)),(r,c))
  assert len(signs)==9
  states=list(signs.values())
  all_planes={(63,)}
  # Use only exact joint active 2×2 feasibility and support forcing on stars.
  @lru_cache(None)
  def blocked_type(pn,qn,li,ri,edge):
   I=[i for i in range(pn)if li>>i&1];J=[j for j in range(qn)if ri>>j&1]
   if not I and not J:return ()
   assert I and J
   if len(I)==1 or len(J)==1:
    return (-1,)if any(not(edge>>(i*qn+j)&1)for i in I for j in J)else ()
   assert len(I)==len(J)==2
   result=[]
   for t,(a,b) in enumerate(states):
    rv=(a,8-a);cv=(b,8-b)
    for x in (1,2,3):
     have=sum(rv[i]for i in range(2)if x>>i&1)
     want=sum(cv[jj]for jj,j in enumerate(J)if any(edge>>(i*qn+j)&1 for ii,i in enumerate(I)if x>>ii&1))
     if have>want:result.append(t);break
   return tuple(result)
  for options in sorted(all_planes):
   modes=[]
   for H in options:
    h=H.bit_count(); assert h in (5,6)
    outside=[i for i in range(K0)if not H>>i&1];m0=sum(1<<i for i in outside)
    for pn in range(2,len(outside)//2+1):
     qn=len(outside)-pn;bn=pn*qn
     if h+bn<12:continue
     graphs=[
      (sum(1<<j for j in J),minhits)
      for budget in range(12-h) for minhits in (12-h-budget,)
      for J in combinations(range(bn),budget)
     ]
     for L in combinations(outside,pn):
      if pn==qn and outside[0] not in L:continue
      R=tuple(i for i in outside if i not in L)
      pm=sum(1<<i for i in L);qm=m0^pm
      # D6 marked external roles 9,10 have the same strict sign.
      if bool(pm>>9&1)!=bool(pm>>10&1):continue
      active=[(sum(1<<i for i,j in enumerate(L)if c>>j&1),sum(1<<i for i,j in enumerate(R)if c>>j&1))for c in C]
      bad={k for k,(a,b) in enumerate(active)if bool(a)!=bool(b)}
      rows0=[]
      for edge,need in graphs:
       S0=[(k,b)for k,(a,z) in enumerate(active)if k not in bad and (b:=blocked_type(pn,qn,a,z,edge))]
       if len(S0)<need:break
       rows0.append((S0,need))
      if len(rows0)!=len(graphs):continue
      x=var();modes.append(x)
      for k in bad:add(-x,-U[k])
      sig={}
      for k,(a,b)in enumerate(active):
       if a.bit_count()!=2 or b.bit_count()!=2:continue
       J=[var()for _ in states];sig[k]=J
       add(-x,-U[k],*J);atmost(J,1)
       for t in J:add(-t,x);add(-t,U[k])
      for G0,need in rows0:
       cert=[]
       for k,S0 in G0:
        if S0==(-1,):cert.append(U[k])
        else:
         assert k in sig
         # Each native target has only one compatible margin state.
         cert.extend(sig[k][q]for q in S0)
       if need==1:add(-x,*cert)
       else:add(-x,thunk(cert,need)[need])
   add(*modes)
 add_transport_graphs(C,U)
 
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
 
 # Augmented graph for the REAL marked parallelogram. Values of T0
 # themselves may be negative; its only two used sums are actual Z4,Z5.
 def add_augmented_graph_choices(C,U):
  from itertools import combinations,product
  from functools import lru_cache
  from collections import defaultdict
  ext=1984
  graph_ids=list(range(255));quota=[8-g.bit_count()for g in graph_ids]
  cho=[]
  for third in (-1,6,7,8):
   P=[9,10]+([]if third<0 else [third])
   Q=[k for k in (6,7,8)if k!=third]
   pe=sum(1<<t for t in P);qe=ext^pe
   nr,nc=len(P),len(Q)+1
   edges=[(i,j)for i in range(nr)for j in range(1,nc)]+[(0,0),(1,0)]
   assert len(edges)==8
   H=defaultdict(int)
   for g in graph_ids:
    N0=[sum(1<<j for j in range(nc)if any(g>>k&1 and a==i and b==j for k,(a,b)in enumerate(edges))) for i in range(nr)]
    for w in range(1,1<<nr):
     v=0
     for i,x in enumerate(N0):
      if w>>i&1:v|=x
     H[w,v]|=1<<g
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
    r=[F0.get(k,Z)for k in P];t=[Z]+[F0.get(k,Z)for k in Q]
    for j,k in enumerate((4,5)):
     c0=F0.get(k,Z)
     r[j]=plus(r[j],c0);t[0]=plus(t[0],c0)
    def sum_vec(L):
     r0=Z
     for x in L:r0=plus(r0,x)
     return r0
    LR=[sum_vec([r[i]for i in range(nr)if w>>i&1])for w in range(1<<nr)]
    LT=[sum_vec([t[i]for i in range(nc)if w>>i&1])for w in range(1<<nc)]
    forms=defaultdict(int)
    for (u,v),g in H.items():
     z=sub(LR[u],LT[v]);assert all(-1<=x<=1 for x in z)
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
   M={}
   for g,k in zip(graph_ids,quota):
    W=tuple(sorted(s for v in C0 for s,m in v if m>>g&1))
    M[W]=max(k,M.get(W,0))
   for W,k in M.items():add(-z,*W)if k==1 else add(-z,thunk(W,k)[k])
  add(*cho)
  print('augmented physical graph modes',len(cho),file=__import__('sys').stderr)
 add_augmented_graph_choices(C,U)
 
with open(outargs.output,'w')as f:
 f.write(f"p cnf {V} {len(D)}\n")
 f.writelines(' '.join(map(str,t))+' 0\n'for t in D)
print(outargs.case,N,V,len(D),'physical incidence anchored',outargs.physical_root)

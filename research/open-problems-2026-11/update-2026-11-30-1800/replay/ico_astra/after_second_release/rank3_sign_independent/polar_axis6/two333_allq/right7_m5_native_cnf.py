#!/usr/bin/env python3
import json, sys
from pathlib import Path
from itertools import combinations
from refined_cnf import mul,sub,sign,O
from polar_partial_gamma import info
args=sys.argv
obj=json.loads(Path(args[1]).read_text())[int(args[2])]
C=obj['C'];N=len(C);K=11
S,A,ZZ,I=info()
P=list(I); QJ=[j for j in range(32)if j not in I]
assert len(P)==12 and len(S)==30
ct=0;F=[]
def var():
 global ct
 ct+=1;return ct
one=var()
def add(*x):
 if one in x:return
 F.append(tuple(v for v in x if v!=-one))
F.append((one,))
def th(L,k):
 a=[one]+[-one]*k
 for v in L:
  b=[one]
  for i in range(1,k+1):
   x,y=a[i],a[i-1]
   if y==-one:w=-one
   elif x==-one and y==one:w=v
   else:
    w=var();add(-x,w);add(-v,-y,w);add(-w,x,v);add(-w,x,y)
   b.append(w)
  a=b
 return a[k]
def orf(L):
 if not L:return -one
 if len(L)==1:return L[0]
 u=var();add(-u,*L)
 for v in L:add(-v,u)
 return u
def am1(L):
 if len(L)<6:
  for i,j in combinations(L,2):add(-i,-j)
 else:add(-th(L,2))
Q=[[var()for _ in C]for j in range(32)]
U=[orf([Q[j][h]for j in range(32)])for h in range(N)]
for j in range(32):add(*Q[j]);am1(Q[j])
for h in range(N):am1([Q[j][h]for j in range(32)])

# Apply true right same-oriented-pair cap after the valid primitive choice.
D=obj['R']['D'];v=obj['R']['v'];off=0;cap=24
for j,x in enumerate(D):
 for a,b in combinations(range(x),2):
  if (a<v[j]) != (b<v[j]):continue
  mask=(1<<(off+a))|(1<<(off+b))
  add(th([U[i] for i,h in enumerate(C) if not h&mask],32-cap))
 off+=x

for h in range(N-31):
 # H3 is transitive within both physical vertex degree classes.
 add(-U[h],Q[P[0]][h],Q[QJ[0]][h],*U[:h])
B=[[orf([Q[j][h]for h,c in enumerate(C)if c>>k&1])for k in range(K)]for j in range(32)]

R=[[var()for k in range(K)]for i in range(30)]
for L in R:add(-th(L,6))
off=0; groups=[]; tw=[]
for g,x in enumerate(D):
 J=list(range(off,off+x));groups.append(J)
 for a,b in combinations(range(x),2):
  tw.append((off+a,off+b,(a<v[g])==(b<v[g])))
 off+=x
# Rank after deleting any actual repeated projective pair: preserved even
# for every true physical row subset (two-shore projective pair injectivity).
gu={}
def inside(m,i):
 k=m,i
 if k not in gu:gu[k]=-orf([x for a,x in enumerate(R[i])if not m>>a&1])
 return gu[k]
def shadow(m,k):add(-th([inside(m,i)for i in range(30)],k+1))
for a,b,_ in tw:
 K0=(1<<a)|(1<<b)
 shadow(K0,0);W=[k for k in range(11)if not K0>>k&1]
 for k in W:shadow(K0|(1<<k),1)
 for k,h in combinations(W,2):shadow(K0|(1<<k)|(1<<h),2)

for k in range(K):
 add(th([B[j][k]for j in range(32)],2))
 add(th([R[i][k]for i in range(30)],2))

# Exact complete positive circuit dictionary, not an optional overcover.
# Each raw positive combination is a genuine nonnegative member of W:
# its physical zero set is the vertex set of an exposed proper face.
local_faces=[0,1,2,4,8,16,32,64,80,128,132,192,256,257,320,384,448,512,544,1024,1032,2048,2050,4096,4112,5120,8192,8196,10240,16384,16385,16896,32768,32800,65536,65544,131072,131074,262144,262160,262208,262224,264192,270336,270532,272384,524288,524292,524416,524420,524800,540672,541057,541184,1048576,1048577,1048832,1048833,1049600,1052672,1053008,1053696,2097152,2097184,2097664,2097696,2228224,4194304,4194312,4195328,4195336,4227072,8388608,8388610,8390656,8390658,8454144,16777216,16777232,16781312,16781328,16842752,16847880,25165824,25231360,25430032,33554432,33554436,33562624,33562628,33685504,33695746,35651584,35782656,36176388,67108864,67108865,67125248,67125249,67141632,67158560,71303168,71335936,72352769,134217728,134217760,134250496,134250528,268435456,268435464,268500992,268501000,402653184,406880264,536870912,536870914,537001984,537001986,671088640,673316896,805306368,813760514,939524096]
Fsmall=[s for s in local_faces if s.bit_count()<=2]
def face_truth(mask,flist,used=None):
 cloud=[-inside(2047^mask,i)for i in range(30)]
 U0=[]
 for f in flist:
  x=var();U0.append(x)
  for i,u in enumerate(cloud):add(-x,-u if f>>i&1 else u)
  if used is not None and f.bit_count()<3:add(-x,-used)
 add(*U0)
for h,mask in enumerate(C):
 face_truth(mask,local_faces,U[h])
for g,J in enumerate(groups):
 for src in combinations(J,3):
  mask=sum(1<<j for j in src);t=[-inside(2047^mask,i)for i in range(30)]
  # These are the 30 physical coords in the generators, not the 32 target
  # assignment entries on the other shore!
  add(th(t,28))
  if len({(j-J[0])<v[g]for j in src})>1:face_truth(mask,Fsmall)
for a,b,ss in tw:
 if ss:
  mask=(1<<a)|(1<<b);add(th([-inside(2047^mask,i)for i in range(30)],20))

short=[orf([Q[j][h]for h,c in enumerate(C)if c.bit_count()<=3])for j in P]
add(th(short,4))

from construct_ico import add as Fadd, neg as Fneg
from fractions import Fraction
def signedforms(t,u):
 a,b=A[t],A[u];d=[(b[i],Fneg(a[i]))for i in range(30)if a[i]!=O or b[i]!=O]
 e=list(d)+[((1,0),O),(O,(1,0))]
 for x,y in combinations(d,2):
  e.extend(((Fadd(x[0],y[0]),Fadd(x[1],y[1])),(sub(x[0],y[0]),sub(x[1],y[1]))))
 R=set()
 for c,f in e:
  s=tuple(sign(Fadd(mul(c,x),mul(f,y)))for x,y in zip(a,b))
  if not any(s):continue
  R.add(max(s,tuple(-z for z in s)))
 return sorted(R)
for sv,j in zip(short,P):
 G=[orf([B[j][k]for k in J])for J in groups]
 t,u=I[j]
 for form in signedforms(t,u):
  L=[i for i,x in enumerate(form)if x>0];H=[i for i,x in enumerate(form)if x<0];assert L and H
  pairs=[(orf([R[i][k]for i in L]),orf([R[i][k]for i in H]))for k in range(K)]
  for g,J in enumerate(groups):
   for k in J:
    p,n=pairs[k];add(sv,-p,n);add(sv,p,-n);add(-G[g],-p,n);add(-G[g],p,-n)
  for i,k,si in tw:
   x,y=pairs[i];p,n=pairs[k]
   if not si:p,n=n,p
   # Positive and negative are forced only when exactly one sign bank is active.
   # Both active carries no sign assertion. Both absent forces actual zero.
   add(-x,y,p,-n);add(x,-y,-p,n)
   add(x,y,-p,n);add(x,y,p,-n)
   add(p,n,-x,y);add(p,n,x,-y)


# A common exact normalization difference for one same-oriented raw pair.
meta=json.loads(Path(args[1]).with_name('polar_switch_meta.json').read_text())
ctr=json.loads(Path(args[1]).with_name('polar_switch_centers.json').read_text())
cla=meta.get(args[2],[])
perm_i={h:i for i,h in enumerate(C)}

# Two mixed triple axes, at most five true short circuits.  Four pure pair
# rays available; the genuine failed pentavalent vertices use >=3 of these.
ctx=[]
for g,J in enumerate(groups):
 if len(J)!=3 or not(0<v[g]<3):continue
 pos=J[:v[g]];neg=J[v[g]:];bank,solo=(pos,neg)if len(pos)==2 else (neg,pos)
 a,b=bank;s=solo[0]
 h=perm_i[(1<<a)|(1<<s)];k=perm_i[(1<<b)|(1<<s)]
 ctx.append((a,b,h,k))
assert len(ctx)==2 and sum(c.bit_count()<=3 for c in C)in (4,5)
three=sum(c.bit_count()<=3 for c in C)==4
P0=[orf([Q[j][h]for j in P])for a,b,i,k in ctx for h in (i,k)]
add(th(P0,4 if three else 3))
for a,b,s0,s1 in ctx:
 m=(1<<a)|(1<<b);twins=[(h,perm_i[c^m])for h,c in enumerate(C)if c>>a&1]
 n=len(twins);d=N-32;assert n-d>=3
 cand=[]
 for cc in ctr:
  if cc['n']<n-d or (cc['F'][0]|cc['F'][1]).bit_count()<2*n-d:continue
  w=cc['w'];pentPairs={j:w[j]for j in P if w[j] in P}
  if three and not pentPairs:continue
  z=var();cand.append(z)
  if three:
   for j in P:
    if j not in pentPairs:add(-z,-Q[j][s0])
  for i,r in enumerate(cc['s']):
   u,v0=R[i][a],R[i][b]
   if r>0:add(-z,u)
   elif r<0:add(-z,v0)
   else:add(-z,-u,v0);add(-z,u,-v0)
  for h,k in twins:
   for j in range(32):
    if not cc['F'][0]>>j&1:add(-z,-Q[j][h])
    if not cc['F'][1]>>j&1:add(-z,-Q[j][k])
    t=w[j];add(-z,-Q[j][h],-U[k],Q[t][k] if t>=0 else -one)
 add(*cand);am1(cand)



# Exact signed transportation.  All functions scoped to prevent clobbering
# any physical golden zero constant or physical matrix name.
def add_transport_graphs(C,U,groups,orient,RHS=True):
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
 label_to_axis={k:i for i,J in enumerate(groups)for k in J}
 sizes=list(map(len,groups))
 def labels(sel):return sum(1<<k for j in sel for k in groups[j])
 all_planes=set()
 short_axis=[]
 for c in C:
  if c.bit_count()!=3:continue
  P0=frozenset(label_to_axis[i] for i in range(K0)if c>>i&1)
  assert len(P0)==3
  short_axis.append(P0)
  if sum(sizes[i]for i in P0)==6:all_planes.add((labels(P0),))
 # There is one specific real plane through every 3-axis and every 2-axis;
 # its actual additional zero groups are at most one singleton.
 for i,h in enumerate(sizes):
  if h!=3:continue
  for j,k in enumerate(sizes):
   if k!=2:continue
   seed={i,j}
   exact={u for P0 in short_axis if seed<=P0 for u in P0 if u not in seed}
   if exact:
    T0=seed|exact
    if sum(sizes[x]for x in T0)>6:add();return
    all_planes.add((labels(T0),))
   else:
    cand={labels(seed)}
    cand.update(labels(seed|{k})for k,z in enumerate(sizes)if z==1)
    all_planes.add(tuple(sorted(cand)))
 # Additional automatic H6 planes, for faces with two triple axes.
 for i,j in combinations(range(len(groups)),2):
  if sizes[i]+sizes[j]==6:all_planes.add((labels({i,j}),))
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
     good=True
     for gi,J in enumerate(groups):
      if H>>J[0]&1:continue
      if len({(bool(pm>>i&1))==(j<orient[gi])for j,i in enumerate(J)})!=1:good=False;break
     if not good:continue
     # Every C is a TRUE positive primitive, even when not assigned to a
     # target.  This check is NOT allowed on an optional over-cover catalogue.
     if any((c&m0)and not(c&pm and c&qm)for c in C):continue
     active=[(sum(1<<i for i,j in enumerate(L)if c>>j&1),sum(1<<i for i,j in enumerate(R)if c>>j&1))for c in C]
     rows0=[]
     for edge,need in graphs:
      S0=[(k,b)for k,(a,z) in enumerate(active)if (b:=blocked_type(pn,qn,a,z,edge))]
      if len(S0)<need:break
      rows0.append((S0,need))
     if len(rows0)!=len(graphs):continue
     x=var();modes.append(x)
     sig={}
     for k,(a,b)in enumerate(active):
      if a.bit_count()!=2 or b.bit_count()!=2:continue
      J=[var()for _ in states];sig[k]=J
      add(-x,-U[k],*J);am1(J)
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
      else:add(-x,th(cert,need))
  add(*modes)
add_transport_graphs(C,U,groups,v)

# Genuine rank-10 minors: all but at most one true factor must hit each.
Gates=json.loads(Path(args[1]).with_name('rank10_gates.json').read_text())
def AND(x,y):
 a=var();add(-a,x);add(-a,y);add(a,-x,-y);return a
from functools import lru_cache
@lru_cache(None)
def rowhit(m,i):return orf([r[i]for a,r in enumerate(R)if m>>a&1])
@lru_cache(None)
def colhit(m,i):return orf([r[i]for a,r in enumerate(B)if m>>a&1])
for m,n in Gates:
 add(-th([-AND(rowhit(n,i),colhit(m,i))for i in range(K)],2))
# Four labels on one projective axis, all true generating shapes.
for g,L in enumerate(groups):
 if len(L)<4:continue
 assert len(L)==4
 m=sum(1<<i for i in L)
 sig={i:i-L[0]<v[g] for i in L}
 x=var();C0=[x]
 add(-x,th([-inside(2047^m,i)for i in range(30)],29))
 for h in range(1,4):
  P=(L[0],L[h]);T=tuple(i for i in L if i not in P)
  if sig[P[0]]==sig[P[1]] and sig[T[0]]==sig[T[1]] and sig[P[0]]!=sig[T[0]]:continue
  a,b=sum(1<<i for i in P),sum(1<<i for i in T)
  t=var();C0.append(t)
  for i in range(30):
   p,q=-inside(2047^a,i),-inside(2047^b,i)
   add(-t,-p,q);add(-t,p,-q)
  for h,c in enumerate(C):
   if c&a==a:add(-t,-U[h])
 add(*C0)

assert O==(0,0)
assert sum(x==O for r in S for x in r)==120
E=[];z=[];mv=[]
for i in range(30):
 for j in range(32):
  if S[i][j]==O:
   for k in range(K):add(-R[i][k],-B[j][k])
  else:
   L=[var()for _ in range(K)]
   for k,x in enumerate(L):add(-x,R[i][k]);add(-x,B[j][k]);add(-R[i][k],-B[j][k],x)
   add(*L);E.append((i,j));z.append(L)
   if len(args)>4:
    a=var();mv.append(a)
    for k,x in enumerate(L):add(-a,-x,*(y for y in L if y!=x))
if len(args)>4:
 for a,b in combinations(range(len(E)),2):
  i,j=E[a];g,h=E[b]
  if i==g or j==h or S[i][h]==O or S[g][j]==O:continue
  if sign(sub(mul(S[i][j],S[g][h]),mul(S[i][h],S[g][j])))<=0:continue
  for k in range(K):add(mv[a],mv[b],-z[a][k],-z[b][k])
assert len(E)==840
with open(args[3],'w')as f:
 print('p cnf',ct,len(F),file=f)
 for r in F:print(*r,0,file=f)
print(len(C),ct,len(F))

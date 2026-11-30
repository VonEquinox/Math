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

B=[[orf([Q[j][h]for h,c in enumerate(C)if c>>k&1])for k in range(K)]for j in range(32)]

off=0;groups=[]
for d in D:groups.append(list(range(off,off+d)));off+=d
for k in range(K):add(th([B[j][k]for j in range(32)],2))
short=[orf([Q[j][h]for h,c in enumerate(C)if c.bit_count()<=3])for j in P]
add(th(short,4))
# A common exact normalization difference for one same-oriented raw pair.
meta=json.loads(Path(args[1]).with_name('polar_switch_meta.json').read_text())
ctr=json.loads(Path(args[1]).with_name('polar_switch_centers.json').read_text())
md=meta.get(args[2],{'banks':[],'stabilizer':{}});cla=md['banks']
perm_i={h:i for i,h in enumerate(C)}
banks_calibrated=[];calids=[]
for mode in cla:
 a,b=mode['p'],mode['q'];K0=(1<<a)|(1<<b); kL=mode['K']
 twins=[(h,perm_i[c^K0])for h,c in enumerate(C)if c>>a&1]
 assert twins and len(twins)==mode['t'] and all(C[h2]>>b&1 for h,h2 in twins)
 opts=[]
 for tc in kL:
  cc=ctr[tc]; w=cc['w'];m=var();opts.append(m)
  for h,h2 in twins:
   for j in range(32):
    if not cc['F'][0]>>j&1:add(-m,-Q[j][h])
    if not cc['F'][1]>>j&1:add(-m,-Q[j][h2])
    k=w[j];add(-m,-Q[j][h],-U[h2],Q[k][h2] if k>=0 else -one)
 add(*opts)
 am1(opts)
 banks_calibrated.append((a,b,[(m,ctr[k])for m,k in zip(opts,kL)]))
 calids.append(dict(zip(kL,opts)))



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


if len(calids)>=2:
 for a,k in calids[0].items():
  for b,l in calids[1].items():
   if b not in md['stabilizer'][str(a)]:add(-k,-l)

# Primary physical R is only an availability envelope. Mode-forced sign-zero
# links propagate absence, not positivity. A true factor lies beneath the
# envelope after both passes. All actual axis banks have≤3 raw labels.
def andf(L):return -orf([-x for x in L])
assert O==(0,0) and sum(S[i][j]==O for i in range(30)for j in range(32))==120
AV=[]
for i in range(30):
 L=[j for j in range(32)if S[i][j]==O]
 avail=[-orf([B[j][k]for j in L])for k in range(K)]
 nb=[[]for _ in range(K)]
 for a,b,modes in banks_calibrated:
  z=orf([u for u,cc in modes if cc['s'][i]==0])
  if z!=-one:nb[a].append((z,b));nb[b].append((z,a))
 for _ in range(2):
  avail=[andf([avail[k],*[orf([-z,avail[j]])for z,j in nb[k]]])for k in range(K)]
 for a,b,modes in banks_calibrated:
  for u,cc in modes:
   sg=cc['s'][i]
   if sg>0:add(-u,avail[a])
   if sg<0:add(-u,avail[b])
 AV.append(avail)
 for j in range(32):
  if S[i][j]!=O:add(*[andf([avail[k],B[j][k]])for k in range(K)])
for k in range(K):add(th([x[k]for x in AV],2))
for j,L in enumerate(groups):
 if len(L)>=3:
  for T in combinations(L,3):add(th([orf([x[k]for k in T])for x in AV],28))
 for a,b in combinations(L,2):
  same=(a-L[0]<v[j])==(b-L[0]<v[j])
  add(th([orf([z[a],z[b]])for z in AV],20 if same else 25))


# All physical native square blocks under two fixed actual projective centers.
SQ=json.loads(Path(args[1]).with_name('square_cap.json').read_text())['cap']
def ax(k):return next(i for i,L in enumerate(groups)if k in L)
for (a,b,cm),(c,d,cn) in combinations(banks_calibrated,2):
 if ax(a)==ax(c):continue
 masks=(1<<a)|(1<<c);X=(1<<a)|(1<<b);Y=(1<<c)|(1<<d)
 sq=[]
 for i,h in enumerate(C):
  if h&masks==masks:
   sq.append(andf([U[perm_i[t]]for t in (h,h^X,h^Y,h^X^Y)]))
 if not sq:continue
 T0={u:th(sq,u)for u in range(1,min(5,len(sq))+1)}
 for e,C0 in cm:
  for f,C1 in cn:
   k=SQ.get('|'.join(sorted([C0['C'],C1['C']])),0)
   if len(sq)>k:add(-e,-f,-T0[k+1])
# A true nonnegative W primitive cannot vanish at two non-cofacial
# original vertices; only FORCED missing rows use the AV envelope.
badpairs=[(i,j)for i,j in combinations(range(30),2)if not any((m>>i&1)and(m>>j&1)for m in ZZ)]
assert len(badpairs)==315
for c in C:
 I0=[i for i in range(K)if c>>i&1]
 for i,j in badpairs:add(*(AV[i][k]for k in I0),*(AV[j][k]for k in I0))

with open(args[3],'w')as f:
 print('p cnf',ct,len(F),file=f)
 for r in F:print(*r,0,file=f)
print(len(C),ct,len(F))

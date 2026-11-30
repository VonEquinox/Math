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
def add_transport_graphs(C,U,groups,orient,exact_configs):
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
 signed_bank={k:(j,int(k-I[0]<orient[j])) for j,I in enumerate(groups) for k in I}
 def shared_sig(c):
  K=tuple(signed_bank[k] for k in range(K0) if c>>k&1)
  assert len(K)==4 and len({j for j,_ in K})==4
  return K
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
 def encode_plane(x,H,L,R,allowed):
  L=tuple(L);R=tuple(R)
  h=H.bit_count(); pn=len(L);qn=len(R);bn=pn*qn
  assert h in (5,6) and pn<=qn and L==tuple(sorted(L)) and R==tuple(sorted(R))
  pm=sum(1<<i for i in L);qm=sum(1<<i for i in R);m0=pm|qm
  assert (H|m0)==((1<<K0)-1) and not H&m0 and not pm&qm
  if h+bn<12 or any((c&m0)and not(c&pm and c&qm)for c in C):add(-x);return
  graphs=[
   (sum(1<<j for j in J),minhits)
   for budget in range(12-h) for minhits in (12-h-budget,)
   for J in combinations(range(bn),budget)
  ]
  active=[(sum(1<<i for i,j in enumerate(L)if c>>j&1),sum(1<<i for i,j in enumerate(R)if c>>j&1))for c in C]
  rows0=[]
  for edge,need in graphs:
   S0=[(k,b)for k,(a,z) in enumerate(active)if (b:=blocked_type(pn,qn,a,z,edge))]
   if len(S0)<need:add(-x);return
   rows0.append((S0,need))
  keys={}
  for k,(a,b)in enumerate(active):
   if a.bit_count()!=2 or b.bit_count()!=2:continue
   K=shared_sig(C[k])
   keys.setdefault(K,[]).append(k)
  sig={}
  for K,ii in sorted(keys.items()):
   # Positively rescaling same-oriented raw rays leaves a single
   # normalized 4-axis CIRCUIT, not merely the same sign pattern.
   # Its nine-state comparison must be identical in all variants.
   keep=set(range(9))
   for k in ii:keep.intersection_update(allowed.get(str(k),range(9)))
   J=[var() if t in keep else -one for t in range(9)]
   am1([t for t in J if t!=-one])
   for t in J:
    if t!=-one:add(-t,x)
   for k in ii:
    add(-x,-U[k],*J)
    # Count ONLY chosen targets, never optional dictionaries.
    sig[k]=[-orf([-U[k],-t]) for t in J]
  for G0,need in rows0:
   cert=[]
   for k,S0 in G0:
    if S0==(-1,):cert.append(U[k])
    else:
     assert k in sig
     cert.extend(sig[k][q]for q in S0)
   if need==1:add(-x,*cert)
   else:add(-x,th(cert,need))
 if exact_configs:
  ms=([one] if len(exact_configs)==1 else [var()for _ in exact_configs])
  add(*ms);am1(ms)
  for x,cf in zip(ms,exact_configs):
   for H,L,R in cf['planes']:
    encode_plane(x,H,L,R,cf['allowed'].get(str(H),{}))
  return
 for options in sorted(all_planes):
  modes=[]
  for H in options:
   h=H.bit_count(); assert h in (5,6)
   outside=[i for i in range(K0)if not H>>i&1]
   for pn in range(2,len(outside)//2+1):
    for L in combinations(outside,pn):
     if 2*pn==len(outside) and outside[0] not in L:continue
     R=tuple(i for i in outside if i not in L);pm=sum(1<<i for i in L)
     if any(not H>>J[0]&1 and len({(bool(pm>>i&1))==(j<orient[gi])for j,i in enumerate(J)})!=1 for gi,J in enumerate(groups)):continue
     modes.append(x:=var())
     encode_plane(x,H,L,R,{})
  add(*modes)
exact_shared=json.loads(Path(args[1]).with_name('exact_plane.json').read_text())
add_transport_graphs(C,U,groups,v,exact_shared.get(args[2],[]))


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


# A physical raw support witness (not just the upper envelope).
Rraw=[[var()for _ in range(K)]for i in range(30)]
for i,row in enumerate(Rraw):
 add(*row);add(-th(row,6))
 for a,b in zip(row,AV[i]):add(-a,b)
 for j in range(32):
  if S[i][j]!=O:add(*[andf([a,b])for a,b in zip(row,B[j])])
 for a,b,modes in banks_calibrated:
  for w,m in modes:
   k=m['s'][i]
   if k>0:add(-w,row[a])
   if k<0:add(-w,row[b])
   if k==0:
    add(-w,-row[a],row[b]);add(-w,row[a],-row[b])
for k in range(K):add(th([r[k]for r in Rraw],2))
for c in C:
 Ks=[k for k in range(K)if c>>k&1]
 for x,y in badpairs:add(*(Rraw[x][k]for k in Ks),*(Rraw[y][k]for k in Ks))
# In a minimum physical R-supported solution inside this exact signed
# projective configuration, any two raw same-axis columns are incomparable.
for T0 in groups:
 for p,q in combinations(T0,2):
  add(*(andf([r[p],-r[q]])for r in Rraw))
  add(*(andf([r[q],-r[p]])for r in Rraw))
# Exact stress signs from two genuine local forms at every pentavalent
# target. Every actual R supplies a simultaneous assignment.
from gale_full_vertex_space import ker
from construct_ico import dot as golden_dot, cross as golden_cross, neg as golden_neg
assert len(A)==24 and len(I)==12 and set.union(*(set(t)for t in I.values()))==set(range(24))
sgs=[[[var(),var()]for k in range(K)]for j in A]
for j,q in enumerate(A):
 qp=[i for i,p in enumerate(q)if sign(p)>0];qn=[i for i,p in enumerate(q)if sign(p)<0]
 assert qp and qn and len(qp)+len(qn)<=5
 for k,(hp,hn) in enumerate(sgs[j]):
  p=orf([Rraw[i][k]for i in qp]);n=orf([Rraw[i][k]for i in qn])
  add(-hp,-hn);add(-hp,p);add(-hn,n)
  add(-p,n,hp);add(-n,p,hn)
for j,L in enumerate(groups):
 for a,b in combinations(L,2):
  sig=1 if (a-L[0]<v[j])==(b-L[0]<v[j])else -1
  for X in sgs:
   for p,q in zip(X[a],X[b][::sig]):add(-p,q);add(p,-q)
def signpair(Y,z):
 for e in Y:add(-e,*z)
 for e in z:add(-e,*Y)
rel=set()
Pstress=list(zip(*ker(list(zip(*A)))))
assert len(Pstress)==24 and len(Pstress[0])==3
for a,b in combinations(Pstress,2):
 c=golden_cross(a,b)
 if c==(O,O,O):continue
 w=tuple(sign(golden_dot(c,p))for p in Pstress)
 if next(t for t in w if t)<0:w=tuple(-x for x in w)
 rel.add(w)
for w in sorted(rel):
 for k in range(K):
  a=[sgs[j][k][int(v<0)]for j,v in enumerate(w)if v]
  b=[sgs[j][k][int(v>0)]for j,v in enumerate(w)if v]
  x,y=orf(a),orf(b);add(-x,y);add(-y,x)
# Every 24-form local stress row acts on a REAL rank-three dictionary:
# even unused primitives have a strictly positive balancing coefficient
# ray.  A nonzero row lies in ker(B^T) and cannot have either sign
# singleton at minimum width, else a generator can be absorbed.
for r in sgs:
 pp=[p for p,n in r];nn=[n for p,n in r]
 aa=orf(pp+nn);add(-aa,th(pp,2));add(-aa,th(nn,2))
 for c in C:
  x=orf([p for k,p in enumerate(pp)if c>>k&1])
  y=orf([n for k,n in enumerate(nn)if c>>k&1])
  add(-x,y);add(-y,x)
# One actual six-axis χ (up to reversal) for every local scalar
# form, not separate choices of its underlying projective order type.
from itertools import product
COV=json.loads(Path(__file__).with_name('stress_cov.json').read_text())
dd=COV['chi'][args[2]];assert dd['D']==D and dd['v']==v
rr=[I[0]for I in groups];to_bit={j:1<<j for j in range(6)}
targets={tuple(1 if a>>k&1 else -1 if b>>k&1 else 0 for k in rr)for a,b in COV['cov'][args[2]]}
def cov(basis):
 mm=dict(zip(combinations(range(6),3),basis))
 def cc(a,b,c):
  if c==a or c==b:return 0
  return mm[tuple(sorted((a,b,c)))]*(-1 if a<c<b else 1)
 R=set()
 for a,b in combinations(range(6),2):
  s=[cc(a,b,c)*(1 if v[c]>0 else -1)for c in range(6)]
  x=sum(1<<i for i in range(6)if s[i]>0);y=sum(1<<i for i in range(6)if s[i]<0)
  R.update([(x,y),(y,x)])
 F={(0,0)};W=[(0,0)]
 for p,q in W:
  for a,b in R:
   if p&b or q&a:continue
   x=p|a;y=q|b
   if (x,y)not in F:F.add((x,y));W.append((x,y))
 return frozenset(tuple(1 if p>>i&1 else -1 if q>>i&1 else 0 for i in range(6))for p,q in F)
A0={cov(x)&targets for x in dd['chi']}
assert set.union(*(set(t)for t in A0))==targets
AT=sorted(map(sorted,A0));M=[one]if len(AT)==1 else [var()for _ in AT]
add(*M);am1(M)
for lit,G0 in zip(M,AT):
 Part={tuple(t if B0>>i&1 else 2 for i,t in enumerate(x))for x in G0 for B0 in range(1<<6)}
 bad=[q for q in product((-1,0,1,2),repeat=6)
      if q not in Part and all(q[:j]+(2,)+q[j+1:]in Part for j in range(6)if q[j]!=2)]
 for S0 in sgs:
  for pattern in bad:
   row=[]
   for x,k in zip(pattern,rr):
    p,q=S0[k]
    if x>0 and x!=2:row.append(-p)
    if x==-1:row.append(-q)
    if x==0:row.extend((p,q))
   add(-lit,*row)
print('common oriented χ modes',len(AT),'full sign patterns',len(targets),file=sys.stderr)
all_fs={}; fs=[]
for j,Z in I.items():
 a,b=Z
 h=orf([q for jj in Z for p in sgs[jj]for q in p]);all_fs[j]=h;fs.append(h)
 is4=orf([Q[j][h]for h,c in enumerate(C)if c.bit_count()==4])
 add(-is4,-h)
 is3=orf([Q[j][h]for h,c in enumerate(C)if c.bit_count()==3])
 zs=[var()for _ in range(4)];add(-is3,*zs)
 for z in zs:add(-z,is3)
 for k in range(K):
  for q in sgs[a][k]:add(-zs[0],-q)
  for q in sgs[b][k]:add(-zs[1],-q)
  for z,t in zip(zs[2:],(1,-1)):
   for q,r in zip(sgs[a][k],sgs[b][k][::t]):
    add(-z,-q,r);add(-z,q,-r)
add(th(fs,4))
print('exact polar stress sign necessities; signed cofactor relations',len(rel),file=sys.stderr)

# On the opposite shore the actual selected B rows yield integer primal
# local trits. Each lies in ker(R), hence is orthogonal to every
# true covector of the SAME exact projective configuration.
from construct_ico import O as nil
graph=json.loads(Path(__file__).with_name('k6Native.json').read_text())['edge']
assert len(graph)==30 and len({tuple(x)for x in graph})==30
tri=[j for j,m in enumerate(ZZ)if m.bit_count()==3]
pent=[j for j,m in enumerate(ZZ)if m.bit_count()==5]
assert len(tri)==20 and len(pent)==12
LPS=[[j for j in tri if ZZ[j]>>i&1]for i in range(30)]
LNS=[[j for j in pent if ZZ[j]>>i&1]for i in range(30)]
assert all(len(p)==len(n)==2 for p,n in zip(LPS,LNS))
Praw=[[[var(),var()]for k in range(K)]for i in range(30)]
pf=[]
for i,X in enumerate(Praw):
 a,b=LPS[i],LNS[i]
 for k,(sp,sn) in enumerate(X):
  p=orf([B[j][k]for j in a]);n=orf([B[j][k]for j in b])
  add(-sp,-sn);add(-sp,p);add(-sn,n);add(-p,n,sp);add(-n,p,sn)
  add(-Rraw[i][k],-sp);add(-Rraw[i][k],-sn)
 p=[y[0]for y in X];q=[y[1]for y in X]
 active=orf(p+q);pf.append(active);add(-active,th(p,2));add(-active,th(q,2))
 for rr0 in Rraw:
  x=orf([andf([u,v])for u,v in zip(p,rr0)])
  y=orf([andf([u,v])for u,v in zip(q,rr0)])
  add(-x,y);add(-y,x)
add(th(pf,11))
for k in range(6):add(th([pf[j]for j,(x,y) in enumerate(graph)if x==k or y==k],2))
assert all(sum(((u==a)-(v==a))*((j in LPS[i])-(j in LNS[i]))for i,(u,v) in enumerate(graph))==0 for a in range(6)for j in range(32))
for w in range(2,64,2):
 R0=[(i,int(not(w>>a&1)))for i,(a,b) in enumerate(graph)if bool(w>>a&1)!=bool(w>>b&1)]
 for k in range(K):
  a=orf([Praw[i][k][z]for i,z in R0]);b=orf([Praw[i][k][1-z]for i,z in R0])
  add(-a,b);add(-b,a)
# Coefficients can be forgotten, but not the signs of their products.
for a0,A0 in zip(M,AT):
 T0=[t for t in A0 if any(t) and next(z for z in t if z)>0]
 minimal=[t for t in T0 if not any(sum(x!=0 for x in q)<sum(x!=0 for x in t) and all(x==0 or y!=0 for x,y in zip(q,t))for q in T0)]
 for t in minimal:
  tt=[(k,(t[i] if ((j<v[i])==(v[i]>0)) else -t[i]))for i,J in enumerate(groups)for j,k in enumerate(J)if t[i]]
  for X in Praw:
   p=orf([X[k][int(z<0)]for k,z in tt]);q=orf([X[k][int(z>0)]for k,z in tt])
   add(-a0,-p,q);add(-a0,-q,p)
for X in sgs:
 for Y in Praw:
  p=orf([andf([a,c])for pp,qq in zip(X,Y)for a,c in zip(pp,qq)])
  q=orf([andf([a,c])for pp,qq in zip(X,Y)for a,c in zip(pp,qq[::-1])])
  add(-p,q);add(-q,p)
with open(args[3],'w')as f:
 print('p cnf',ct,len(F),file=f)
 for r in F:print(*r,0,file=f)
print(len(C),ct,len(F))

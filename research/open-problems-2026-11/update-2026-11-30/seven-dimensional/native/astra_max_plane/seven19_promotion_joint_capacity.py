"""Exact weight of genuine simultaneous promotion targets. Also test the 19-row 1/6 cases
by all original unit-plane type spectra, not rounded lower-dimensional shadow weights.
"""
from fractions import Fraction as F
from functools import lru_cache
from collections import Counter
from itertools import combinations
from math import factorial
from seven19_seed_price_replay import E,CUT,cube
from seven19_actual_promotion_weight import weights
def phase(F0,N=8):
 ed={tuple(sorted(x))for x in F0};assert all(0<=i<j<N for i,j in ed)
 unseen=set(x for e in ed for x in e);components=[]
 while unseen:
  root=min(unseen);color={root:0};queue=[root];unseen.remove(root)
  for a in queue:
   for u,v in ed:
    if a not in (u,v):continue
    b=v if a==u else u
    if b not in color:color[b]=1-color[a];queue.append(b);unseen.remove(b)
    elif color[a]==color[b]:return None
  a=[u for u,b in color.items()if b==0];b=[u for u,b in color.items()if b==1];components.append((a,b))
 return components
@lru_cache(None)
def beta(a,b):return F(factorial(a)*factorial(b),factorial(a+b+1))
@lru_cache(None)
def measure(C):
 if C is None:return F(0)
 if not C:return F(0) # no promotion asks for no specific starting cut; used only when at least one cut.
 (a,b),*R=C;X=Counter({(a-1,b-1):1})
 for a,b in R:
  N=Counter()
  for (i,j),k in X.items():N[i+a,j+b]+=k;N[i+b,j+a]+=k
  X=N
 return sum((beta(i,j)*n for (i,j),n in X.items()),F(0))
def shape(edges):
 cc=phase(edges)
 if cc is None:return None
 return tuple(sorted(tuple(sorted((len(a),len(b))))for a,b in cc))
def hit(edges):
 q=cube
 for e in edges:q&=CUT[e]
 return q
def ex(P):
 return tuple(sorted(tuple(sorted((i,j)))for a,b in P for i in a for j in b))
def bipartitions(N=8):
 def rec(U):
  if not U:yield ();return
  a,*b=U
  yield from rec(tuple(b))
  for mask in range(1,1<<len(b)):
   K=[u for j,u in enumerate(b)if mask>>j&1];P=tuple(u for u in b if u not in K)
   for v in range((1<<len(K))-1):
    A=[a]+[u for j,u in enumerate(K)if v>>j&1];B=[u for u in K if u not in A]
    for Q in rec(P):yield ((A,B),)+Q
 return rec(tuple(range(N)))
def audit():
 S=Counter();nt=0;hist=Counter();W=weights();tt=set()
 for P in bipartitions():
  if not P:continue
  ed=ex(P);assert ed not in tt;tt.add(ed);q=hit(ed);sh=shape(ed);w=measure(sh)
  assert sh and q and w==sum(W[i]for i in range(1,128)if q>>i&1)
  assert set(ed)=={e for e in E if q&CUT[e]==q}
  ns=[[sum(3**k for k,uv in enumerate(ed)if j in uv)for j in range(8)],sum(3**k for k in range(len(ed)))]
  a,d=ns;x=[0]*128;gm=0
  for s in range(1,128):
   x[s]=x[s&(s-1)]+a[(s&-s).bit_length()-1]
   if x[s]==d:gm|=1<<s
  assert gm==q
  nt+=1
  if len(ed)>1 and w>=F(3,20):S[sh]+=1
  if w==F(1,6):hist[(sh,q.bit_count())]+=1
 assert set(S)=={((1,s),)for s in range(2,7)}|{((2,2),),((1,1),(1,1)),((1,1),(1,2))}
 print('PASS all nonempty complete-bipartite promotion graphs on eight labels',nt,'near viable spectra',dict(S),'tight capacity 1/6',dict(hist),flush=True)
def parts(total,b=1):
 if total==0:yield ();return
 for k in range(b,total+1):
  for p in parts(total-k,k):yield (k,)+p
def sig(h):
 S=[0]*4;ew=0
 for j in range(1,128):
  if h>>j&1:
   n=j.bit_count();S[min(n,8-n)-1]+=1;ew+=(-1)**n
 return S+[ew]
def types():
 out=[]
 for p in parts(6):
  b=[0]*(8-len(p))+list(p);a=[1-x for x in reversed(b)]
  ss=[0]*128;h=0
  for j in range(1,128):
   ss[j]=ss[j&(j-1)]+a[(j&-j).bit_length()-1]
   if ss[j]==1:h|=1<<j
  out.append((tuple(sorted(p,reverse=True)),a,sig(h)))
 return out
def spectrum():
 C=types();print('Unit types [trimmed integer deficit partition: 4 incidence layers + Walsh8]',[(u,d)for u,a,d in C],flush=True)
 cz=next(j for j,(p,a,d)in enumerate(C)if p==(1,1,1,1,1,1))
 H=[((1,6),[[[0],[1,2,3,4,5,6]]]),((2,2),[[[0,1],[2,3]]]),((3,2),[[[0],[1,2]],[[3],[4]]])]
 Z=[]
 for label,Q in H:
  y=hit(ex(Q));s=sig(y);D=[u-v for u,v in zip([56,196,393,246,-7],s)]
  for p in (6,7): # 8 impossible: raw row can be promoted to a 9th cut
   T=[v-p*w for v,w in zip(D,C[cz][2])];A=[(u,v)for j,(u,a,v)in enumerate(C)if j!=cz];bb=[]
   def rec(i,k,rest,z):
    if i==len(A)-1:
     if rest==[u*k for u in A[i][1]]:bb.append(z+(k,))
     return
    h=A[i][1]
    for s in range(k+1):
     if any(a<0 for a in rest[:4]):break
     rec(i+1,k-s,[a-s*b for a,b in zip(rest,h)],z+(s,))
   rec(0,18-p,T,())
   print('TIGHT RAW',label,'q',p,'exception shape',s,'unit frequency possibilities',len(bb),flush=True)
   for u in bb:print(' ',[(A[i][0],v)for i,v in enumerate(u)if v],flush=True)
   Z.append((label,p,bb))
 return Z
if __name__=='__main__':
 import sys
 if 'spectrum'in sys.argv:spectrum()
 else:audit()

def walsh(h,I):
 return sum((-1)**((s&I).bit_count())for s in range(1,128)if h>>s&1)
def mask(a):
 h=0;ss=[0]*128
 for i in range(1,128):
  ss[i]=ss[i&(i-1)]+a[(i&-i).bit_length()-1]
  if ss[i]==1:h|=1<<i
 return h
def six_values():
 D={}
 for p,a,_ in types():
  D[p]=[walsh(mask(a),sum(1<<i for i in I))for I in combinations(range(8),6)]
 assert min(D[(2,2,1,1)])==-40 and max(D[(2,2,1,1)])==0
 assert min(D[(4,1,1)])==-20 and max(D[(4,1,1)])==0
 assert min(D[(3,2,1)])==-30 and max(D[(3,2,1)])==10
 assert set(D[(6,)])=={-5,-3}
 for p in ((1,1,1,1,1,1),(2,1,1,1,1),(3,1,1,1)):assert set(D[p])=={0}
 assert max(D[(5,1)])==0
 return D
def sharp_route():
 P=spectrum();assert [(u,p,len(v))for u,p,v in P]==[((1,6),6,0),((1,6),7,1),((2,2),6,2),((2,2),7,2),((3,2),6,2),((3,2),7,2)]
 D=six_values();A=[p for p,a,s in types()if p!=(1,1,1,1,1,1)]
 for shape,g,bb in P:
  for b in bb:
   z={a:m for a,m in zip(A,b)if m}
   chosen=(4,1,1)if shape==(1,6)else (2,2,1,1)
   assert z[chosen]>=1
   q=7+(2 if shape==(1,6)else 16)+min(D[chosen])+sum((m-(key==chosen))*max(D[key])for key,m in z.items())
   assert q < -2;print('all signed on one 6th frequency; max',q,'vs minus two',shape,g,flush=True)
 print('PASS all actual promotion-graph capacity 1/6 real branches contradiction (all remaining 18 extreme/unit)')

def star5_spectrum():
 F0=[(0,j)for j in range(1,6)];h=hit(F0);s=sig(h);assert s==[1,2,1,0,0] and measure(shape(F0))==F(1,5)
 E0=[(0,0,7),(0,3,3),(1,2,1)];U=types();T=[(p,d)for p,a,d in U if p!=(1,1,1,1,1,1)];P=six_values()
 for j in (6,7):
  for u,v,w in E0:
   D=[z-y-j*t for z,y,t in zip([56,196+u,392+v,245+w,u-v+w-7],s,[2,12,30,20,0])]
   sol=[]
   def go(i,m,k,B):
    if i==len(T)-1:
     if k==[m*a for a in T[i][1]]:sol.append(B+(m,))
     return
    V=T[i][1]
    for t in range(m+1):
     if any(a<0 for a in k[:4]):break
     go(i+1,m-t,[a-b*t for a,b in zip(k,V)],B+(t,))
   go(0,18-j,D,());nr=0
   for a in sol:
    z={p:n for (p,d),n in zip(T,a)if n}
    ub={key:7+4+min(P[key])+sum((m-(q==key))*max(P[q])for q,m in z.items())for key in z}
    if ub and min(ub.values())<-(u+v+w):continue
    nr+=1;print('STAR5 OPEN signatures',j,(u,v,w),list(z.items()),min(ub.values()),flush=True)
   print('STAR5',j,(u,v,w),'frequency profiles',len(sol),'sixth-char unary survivors',nr,flush=True)
if __name__=='__main__':
 if 'close' in sys.argv:sharp_route()
 if 'star5' in sys.argv:star5_spectrum()

def raw_small_profiles(raw,p,e):
 q=sig(raw);K=[a+b-c for a,b,c in zip([56,196,392,245,-7],list(e)+[e[1]+e[3]-e[0]-e[2]],q)]
 T=[(u,d)for u,a,d in types()if u!=(1,1,1,1,1,1)];D=[a-p*z for a,z in zip(K,[2,12,30,20,0])];s=[]
 def rec(i,l,r,b):
  if i==len(T)-1:
   if r==[v*l for v in T[i][1]]:s.append({u:k for (u,d),k in zip(T,b+(l,))if k})
   return
  V=T[i][1]
  for n in range(l+1):
   if any(a<0 for a in r[:4]):break
   rec(i+1,l-n,[a-b*n for a,b in zip(r,V)],b+(n,))
 rec(0,18-p,D,())
 return s
def star4_spectrum():
 r=hit([(0,i)for i in range(1,5)]);w=weights();Q=[r,sum(1<<s for s in range(1,128)if r>>s&1 and (s>>5^s>>6)&1==0),sum(1<<s for s in range(1,128)if r>>s&1 and ((s>>5)&7)in (0,7))]
 assert [sum(w[s]for s in range(1,128)if h>>s&1)*420 for h in Q]==[105,77,63]
 U=six_values();six=[sum(1<<i for i in J)for J in combinations(range(8),6)]
 for raw in Q:
  b=int(sum(w[s]for s in range(1,128)if raw>>s&1)*420)-63;rhs=[(0,p,q,r)for p in range(b//10+1)for q in range(b//4+1)for r in range(b//3+1)if 10*p+4*q+3*r==b];h=max(walsh(raw,I)for I in six)
  for p in (6,7):
   for u in rhs:
    V=raw_small_profiles(raw,p,u);good=[]
    for v in V:
     up={key:7+h+min(U[key])+sum((m-(q==key))*max(U[q])for q,m in v.items())for key in v}
     if min(up.values())< -sum(u):continue
     good.append(v)
    print('STAR4',b,p,u,'profiles',len(V),'remaining',len(good),'sup on raw',h,flush=True)
    for x in good:print('STAR4 OPEN',x)
if __name__=='__main__' and 'star4'in sys.argv:star4_spectrum()

def crosscheck_star4_arrows():
 from itertools import permutations
 from itertools import product
 V=list(combinations(range(8),2));N=len(V);keys={k:j for j,k in enumerate(V)};J=[sum(1<<i for i in range(8)if i not in p)for p in V]
 T=[]
 for z,a,b in permutations(range(8),3):
  coeff=[1]*8;coeff[z]=0;coeff[a]=-2;coeff[b]=-1;h=mask(coeff);wa=[walsh(h,I)for I in J];mn=keys[tuple(sorted((z,a)))];pl=keys[tuple(sorted((z,b)))]
  assert wa[mn]==-30 and wa[pl]==10 and wa.count(-10)==5 and wa.count(0)==21
  T.append((mn,pl,wa))
 Q={i:[t for t in T if t[1]==i]for i in range(N)}
 # First local demand alone: every negative frequency must see a different +10.
 # Enumerate all physical possibilities for the three typed directions on distinct labelled target pairs.
 W9=set();W13=set()
 for m1 in T:
  for m2 in Q[m1[0]]:
   for m3 in T:
    uv=[m1,m2,m3];k=tuple(sorted((a,b)for a,b,v in uv))
    # A witness with a positive from the third rather than second is equivalent by swapping them.
    Z=[7+sum(t[2][m[0]]for t in uv)for m in uv]
    if min(Z)>=-9:W9.add(k)
    if min(Z)>=-13:W13.add((k,tuple(sorted((m[0],7+sum(t[2][m[0]]for t in uv))for m in uv))))
 assert not W9
 for k,z in W13:
  assert {u for u,v in k}=={v for u,v in k} and len(set(z))==3 and {a for i,a in z}=={-13}
  X=sorted({i for i,v in z});I=[J[i]for i in X]
  assert I[0]^I[1]^I[2]==255
  assert not any(all(((s&j).bit_count()&1) for j in I)for s in range(1,128)if s.bit_count()%2==0)
 assert W13
 print('Independent exact star-four arrow dual: 9-excess can pay none; 13-excess has',len(W13),'labelled oriented cycles, every one forces all odd excess.',flush=True)
if __name__=='__main__'and 'arrows'in sys.argv:crosscheck_star4_arrows()

def trace_subspaces(n):
 V=list(range(1,1<<n))
 def red(d,K):
  for i,r in K:
   if d[i]:
    t=d[i];d=[(u-t*v)%257 for u,v in zip(d,r)]
  return d
 def row(s):return [s>>i&1 for i in range(n)]
 for k in range(n):
  for P in combinations(V,k):
   K=[]
   for s in P:
    v=red(row(s),K)
    if not any(v):break
    i=next(i for i,z in enumerate(v)if z);v=[a*pow(v[i],-1,257)%257 for a in v];K.append((i,v))
   else:
    out=tuple(s for s in range(1<<n)if not any(red(row(s),K)))
    yield out
def exact_star3_proper():
 W=weights();U=six_values();C6=[sum(1<<i for i in I)for I in combinations(range(8),6)];S=set()
 for Z in trace_subspaces(4):
  if __import__('functools').reduce(int.__or__,Z,0)!=15:continue
  from itertools import permutations
  can=min(tuple(sorted(sum(1<<p[j]for j in range(4)if v>>j&1)for v in Z))for p in permutations(range(4)))
  S.add(can)
 print('all star3 proper traces using every free label, up to perm',len(S))
 for Z in sorted(S):
  masks=[1|(s<<4)for s in Z];H=sum(1<<(min(s,255^s))for s in masks);W0=sum(W[i]for i in range(1,128)if H>>i&1);assert W0<=F(112,420)
  if W0<F(3,20):continue
  b=int(420*W0)-63;e=[(0,p,q,r)for p in range(b//10+1)for q in range(b//4+1)for r in range(b//3+1)if 10*p+4*q+3*r==b]
  mx=max(walsh(H,I)for I in C6);ini=0;n0=0
  for p in (6,7):
   for z in e:
    V=raw_small_profiles(H,p,z);ini+=len(V)
    for v in V:
     up={key:7+mx+min(U[key])+sum((m-(q==key))*max(U[q])for q,m in v.items())for key in v}
     if min(up.values()) < -sum(z):continue
     n0+=1;print('STAR3 OPEN',Z,b,p,z,v,flush=True)
  print('STAR3 PROPER',Z,b,'frequency profiles',ini,'remaining',n0,flush=True)
if __name__=='__main__'and 'star3'in sys.argv:exact_star3_proper()

def raw_third_full():
 from pathlib import Path
 P=Path(__file__).resolve().parent;A=[p for p,c,s in types()if p!=(1,1,1,1,1,1)];U={p:z for p,c,z in types()}
 I=[sum(1<<j for j in q)for q in combinations(range(8),6)];M=six_values()
 def realize(row):
  d,*a=row;V=[0]*128;h=0
  for i in range(1,128):
   V[i]=V[i&(i-1)]+a[(i&-i).bit_length()-1]
   if V[i]==d:h|=1<<i
  return h
 choices=[];answers=[]
 for l in(P/'seven_augmented_orbits.tsv').read_text().splitlines()[1:]:
  rr=tuple(map(int,l.split()[:9]));h=realize(rr);z=sig(h);m=sum(v*s for v,s in zip(z,(60,10,4,3)))
  if 343<=m<=350:choices.append((rr,z,m,[walsh(h,i)for i in I]))
 print('unit deficit full-colour near slot options in [343,350]:',[(x,s,w)for x,s,w,T in choices],flush=True)
 for label,H in [('three-leaf star',hit([(0,1),(0,2),(0,3)])),('two disjoint cuts',hit([(0,1),(2,3)]))]:
  HS=sig(H);assert sum(v*z for v,z in zip((60,10,4,3),HS))==140
  for q in (6,7):
   for d,T,W,V in [(None,[0]*5,420,[0]*28)]+choices:
    N=18-q-bool(d);V0=[e+f+q*g-r for e,f,g,r in zip(HS,T,U[(1,1,1,1,1,1)],[56,196,392,245,-7])];n=0;survive=[]
    def stem(i,k,z,u):
     nonlocal n
     if i==len(A)-1:
      r=[v+k*w for v,w in zip(z,U[A[i]])];E=r[:4]
      if min(E)<0 or r[4]!=E[1]+E[3]-E[0]-E[2]:return
      nu=u+(k,);n+=1;w6=max(V);S=sum(E)
      if any(7+w6+min(M[aa])+sum((b-(aa==ab))*max(M[ab])for ab,b in zip(A,nu)) < -S for aa,c in zip(A,nu)if c):return
      if d and 7+min(V)+sum(c*max(M[aa])for aa,c in zip(A,nu))<-S:return
      survive.append((E,[(aa,c)for aa,c in zip(A,nu)if c]))
      return
     q0=U[A[i]]
     for j in range(k+1):stem(i+1,k-j,[v+j*w for v,w in zip(z,q0)],u+(j,))
    stem(0,N,V0,())
    print('FULL RAW THIRD',label,q,d,'exact frequencies',n,'single 6th survive',len(survive),flush=True)
    for R in survive:print('FULL RAW POSS',R,flush=True);answers.append((label,q,d,*R))
 return answers
if __name__=='__main__'and'full3'in sys.argv:raw_third_full()

def disjoint_proper():
 from collections import Counter
 base=hit([(0,1),(2,3)]);W=weights();N=six_values()
 seen=set()
 for Z in trace_subspaces(4):
  if __import__('functools').reduce(int.__or__,Z,0)!=15:continue
  H=0
  for u in Z:
   for t in (4,8):
    z=1|t|(u<<4);H|=1<<min(z,255^z)
  if H in seen:continue
  seen.add(H);w=sum((W[s]for s in range(1,128)if H>>s&1),F(0))
  if w>=F(3,20):assert int(w*420)in (64,84)
  if int(w*420)==84:assert H.bit_count()==16
 h=base&~CUT[4,5];assert int(sum(W[s]for s in range(1,128)if h>>s&1)*420)==84
 I=[255^(1<<i)^(1<<j)for i,j in combinations(range(8),2)];h6=[walsh(h,i)for i in I];assert Counter(h6)=={0:27,16:1}
 print('proper disjoint promotion, exact star-affine form and pair-equality raw mass after unit filter',len(seen),'4D subspaces checked',sig(h),flush=True)
 for p in (6,7):
  for u in [(0,0,0,7),(0,0,3,3),(0,1,2,1)]:
   k=0;z=raw_small_profiles(h,p,u)
   for n in z:
    E0=sum(u);mn=sum(m*min(N[t])for t,m in n.items());mx=sum(m*max(N[t])for t,m in n.items())
    if 23+mn>E0 or 7+mx<-E0:continue
    if any(23+min(N[t])+sum((m-(t==a))*max(N[a])for a,m in n.items())< -E0 for t in n):continue
    k+=1;print('DISJOINT RAW POSS',(p,u,n),flush=True)
   print('DISJOINT RAW',p,u,len(z),'weak surviving',k,flush=True)
if __name__=='__main__'and'disjoint'in sys.argv:disjoint_proper()

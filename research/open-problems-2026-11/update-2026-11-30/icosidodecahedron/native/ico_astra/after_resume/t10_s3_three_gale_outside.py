"""Overcover the only outside slot on exactly-three residual charts.
Two-monomial signs exact; a minority-cancelling three-monomial sign
needs two exact necessary log inequalities. No unverified LP signs."""
from t10_s3_three_gale_log import *
from itertools import permutations
from collections import Counter
def base_rows(O,Ps,P,n):
 L=[]
 for a,b in O:
  z=[0]*(n+1);z[a]=-1;z[b]=1;L.append((tuple(z),1))
 for (a,b,c),i in Ps.items():
  h=[0]*(n+1);h[a]=h[c]=1;h[b]=-1
  s=P[i]
  if s>0:L.append((tuple(h),1))
  elif s<0:L.append((tuple(-q for q in h),1))
  else:L.extend(((tuple(h),0),(tuple(-q for q in h),0)))
 z=[0]*(n+1);z[-1]=1;L.append((tuple(z),1))
 return L
PER=tuple((p,(-1)**sum(p[i]>p[j]for i,j in ((0,1),(0,2),(1,2))))for p in permutations(range(3)))
def symbolic(v,n):
 H=[]
 for i,c in enumerate(v[0]):
  if not c:H.append(None);continue
  a=[0]*(n+1)
  if v[2] is not None and i==AX[v[2]][1]:a[v[3]]=1
  H.append((sgn(c),tuple(a)))
 return H
def monom(a,b,c,n):
 L=Counter()
 for (i,j,k),sg in PER:
  x,y,z=a[i],b[j],c[k]
  if x is None or y is None or z is None:continue
  p=tuple(r+s+t for r,s,t in zip(x[1],y[1],z[1]))
  L[p]+=x[0]*y[0]*z[0]*sg
 E=sorted((p,s)for p,s in L.items()if s)
 if not E:return (),1
 sg=sgn(E[0][1])
 return tuple((p,s*sg)for p,s in E),sg
def choices(E):
 if not E:return ((0,()),)
 z={sgn(x)for v,x in E};assert len(z)<=2
 if len(z)<2:return ((next(iter(z)),()),)
 W={y:[]for y in z};n=len(E[0][0])
 for h,t in E:
  a=list(h)
  if abs(t)>1:
   assert abs(t)==2;a[-1]+=1
  W[sgn(t)].append(a)
 ext=lambda a,b:tuple(q-r for q,r in zip(a,b))
 if len(E)==2:
  p,=W[1];q,=W[-1];a=ext(p,q);b=tuple(-x for x in a)
  return ((1,((a,1),)),(-1,((b,1),)),(0,((a,0),(b,0))))
 assert len(E)==3 and sorted(map(len,W.values()))==[1,2]
 side=next(k for k,w in W.items()if len(w)==2)
 t=W[-side][0]
 L=tuple((ext(t,i),1)for i in W[side])
 return ((side,()),(-side,L),(0,L))
def mk_extensions(X,A,base,n):
 # A is the exact old chirotope. Every independent original pair
 # already forces any outside signed side if its current count is 1.
 d=dict(zip(triples[9],A))
 def s(i,j,k):return (-1)**((i>j)+(j>k)+(i>k))*d[tuple(sorted((i,j,k)))]
 z={}
 for i,j in combinations(range(9),2):
  if X[i][1]==X[j][1]:z[i,j]={0};continue
  C=Counter(s(i,j,k)for k in range(9)if k!=i and k!=j)
  if min(C[1],C[-1])<1 or C[0]>3:return
  T={-1,0,1}
  if C[1]==1:T&={1}
  if C[-1]==1:T&={-1}
  if C[0]==3:T.discard(0)
  if not T:return
  z[i,j]=T
 V=[symbolic(x,n)for x in X]
 for w in product((-1,1),repeat=3):
  norm=(0,)*(n+1);W=[(x,norm)for x in w]
  H={};P=[];stop=False
  for (i,j),T in z.items():
   E,sg=monom(V[i],V[j],W,n)
   R={x*sg for x in T}
   if E in H:H[E]&=R
   else:H[E]=set(R)
   P.append((E,sg))
   if not H[E]:stop=True;break
  if stop:continue
  G=[(e,tuple((v,l)for v,l in choices(e)if v in r))for e,r in H.items()]
  if any(not q for e,q in G):continue
  G.sort(key=lambda q:len(q[1]))
  B={}
  def expand(i,C):
   if i==len(G):
    ww=dict(zip(z,(B[E]*s for E,s in P)))
    T=[]
    for i,j,k in triples[10]:T.append(d[i,j,k]if k<9 else ww[i,j])
    yield tuple(T);return
   e,qq=G[i]
   for x,L in qq:
    L=list(L)
    if L and not fme(n+1,C+L):continue
    B[e]=x
    yield from expand(i+1,C+L)
  yield from expand(0,base)
D=Counter();out=[]
for ix in keep:
 a,b,T,W=R[ix];c=10-sum(map(sum,a))-sum(b)
 if c!=1:continue
 E=[[s for s in ORDS(b[i])if plan(a,i,s)>=2]for i in range(3)];states=set()
 for ff in product(*E):
  w=[plan(a,i,q)for i,q in enumerate(ff)]
  if sum(f[i]for i in w)<11:continue
  X,M,J,n=all_nom(a,ff,c)
  for Ps,pp in phases(M,J,n):
   B=base_rows(J,Ps,pp,n);L,U=signs(X,M,J,n,Ps);D0=evals(L,U,pp)
   for v in mk_extensions(X,D0,B,n):
    t=tuple((r,s)for v0,r,g,j,s in X)+((10,1),)
    states.add((ix,0,tuple(w),t,v))
 print('outside single real sign overcover',ix,'retained',len(states),flush=True)
 out.extend(sorted(states))
with (P/'t10_s3_three_gale_outside_detwork.dat').open('w')as f0:
 print(len(out),file=f0)
 for id,c,W,X,N in out:print(id,c,*W,*(v for t in X for v in t),*N,file=f0)

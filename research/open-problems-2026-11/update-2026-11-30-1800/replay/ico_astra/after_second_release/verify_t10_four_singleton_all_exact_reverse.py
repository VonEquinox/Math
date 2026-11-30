"""Necessary per-failure group and joint spare budget on W20/W22 inventories.
Allows arbitrary duplicate endpoint circuits; only charges a spare when a
real internal target no longer must use its two selected endpoints."""
from replay_common import *
from native_global_balance_joint_exact import Gp
from math import gcd
import json,subprocess,tempfile
Q=(R/'t10_four_singleton_w20_saturated.py').read_text()
exec(Q[Q.index('G=tuple'):Q.index('W=[(E,Z)')])
exec(Q[Q.index('P=set()'):Q.index('def cr')])
# W physical orbits, preserving true row and column masks.
def vertex(E,Z):return tuple((mask(j for j,e in enumerate(E)if i in e),z)for i,z in enumerate(Z))
def eqv(p,g,r):return tuple(sorted((im(x,g),im(z,r))for x,z in p))
T0=json.loads((FROZEN/'rank5_all_real_graph_zeros.json').read_text())
I=[];Gp0=[]
for w in (20,22):
 D={tuple(sorted(vertex(E,Z))):(E,Z)for E,Z,m in T0 if m[0][-1]==w}
 H0=set(D)
 while H0:
  key=min(H0);E,Z=D[key];Vt=vertex(E,Z);O0={eqv(Vt,g,r)for g,r in GA};assert O0<=H0;H0-=O0
  R0=[i for i,(m,z)in enumerate(Vt)if m.bit_count()>=2]
  G0=[(g,r)for g,r in GA if eqv(Vt,g,r)==key]
  rep={p:i for i,p in enumerate(Vt)}
  for N in (19,20,21):
   if N+1<w:continue
   n=len(R0);ra=[mask(R0.index(p)for p in z if p in R0)for z in E];Gs=[]
   keep=[]
   for J in range(1<<n):
    E0=[j for j,a in enumerate(ra)if a.bit_count()==2 and a&J==a]
    c=J.bit_count()+30-len(E0)
    if c<=N+1:keep.append(J)
   todo=set(keep)
   while todo:
    j=min(todo);U={R0[z]for z in bits(j)}
    suite={mask(R0.index(rep[(im(Vt[p][0],g),im(Vt[p][1],r))])for p in U)for g,r in G0}
    assert suite<=todo;todo-=suite
    Tt=[(g,r)for g,r in G0 if {rep[(im(Vt[p][0],g),im(Vt[p][1],r))]for p in U}==U]
    B0=set(U);Roots=[]
    while B0:
     b=min(B0);Roots.append(b);Jt={rep[(im(Vt[b][0],g),im(Vt[b][1],r))]for g,r in Tt};assert Jt<=B0;B0-=Jt
    U=sorted(U);out=[k for k,z in enumerate(E)if not all(p in U for p in z)]
    G1=[1<<(len(U)+out.index(j))if j in out else mask(U.index(i)for i in z)for j,z in enumerate(E)]
    Gi=[mask(U.index(i)for i in z if i in U)for z in E]
    n0=len(U)+len(out);d=N+1-n0;assert 0<=d<=2
    print('real graph inventory class',w,N,'selected shared',len(U),'extra',d,'b reps',len(Roots),flush=True)
    Gp0.append((w,N,d,*Roots))
         # allow a dedicated source its entire true original slack support.
    RR=[((1<<32)-1)^Z[p]for p in U]+[mask(i for i,x in enumerate(S[j])if x!=O)for j in out]
    LL=RR[:len(U)].copy()
    for j in out:
     shared_cover=0
     for z in E[j]:
      if z in U:shared_cover|=RR[U.index(z)]
     LL.append(RR[len(U)+out.index(j)]&~shared_cover)
    I.append((w,N,d,n0,len(U),[U.index(r)for r in Roots],G1,Gi,RR,LL))
print('total physical inventories',len(I),flush=True)
X0=[]
for N,r in ((19,0),(19,1),(19,2),(20,0),(21,0)):
 for i,X in enumerate(sorted(T[N,r])):
  X0.append((N,i,X))
p=Q.index('def cr');r=Q.index('S0=[]')
exec(Q[p:r])
Jn=[len(X0)]
for N,i,X in X0:
 cir=list(circs(X));assert len(cir)==N
 sh=[sum(all(X[j][k]==0 for j in bits(a))for a in cir)for k in range(4)]
 a=[mask(k for k,z in enumerate(v)if z==0)for v in X]
 aff=[]
 for p0 in cir:
  b=15
  for j in bits(p0):b&=a[j]
  aff.append(b)
 Jn.extend([N,i,*sh,*a,*cir,*aff])
Jn.extend([*(u for e in K for u in e),len(sets),*sorted(sets),*[mask(i for i,x in enumerate(a)if x>0)for a in A],*[mask(i for i,x in enumerate(a)if x<0)for a in A],*[mask(i for i,x in enumerate(v)if x!=O)for v in S],len(I)])
for w,N,d,n0,ne,rr,B,Bi,RR,LL in I:Jn.extend([w,N,d,n0,ne,len(rr),*rr,*B,*Bi,*RR,*LL])
d0=[list(map(int,l.split()))for l in(R/'t10_four_singleton_w20_w22_joint_candidates.dat').open()]
assert len(d0)==1076
d1=[list(map(int,l.split()))for l in(R/'t10_four_singleton_w20_saturated_candidates.dat').open()]
assert len(d1)>=740
off=len(T[19,0])+len(T[19,1])+len(T[19,2])+len(T[20,0])
data=([[L[0]+1,off,*L[5:10]]for L in d0]+[[0,*L[:6]]for L in d1])[::-1]
Jn.extend([len(data),*(x for row in data for x in row)])
with tempfile.TemporaryDirectory(prefix='ico_four_singleton_spares_')as d:
 p=Path(d)/'go';subprocess.run(['g++','-std=c++17','-O3','-march=native',R/'verify_t10_four_singleton_all_exact_reverse.cpp','-o',p],check=True)
 with(R/'verify_t10_four_singleton_all_exact_reverse_candidates.dat').open('w')as f:
  subprocess.run([p],input=' '.join(map(str,Jn))+'\n',text=True,stdout=f,check=True)

"""Actual W20 inventory singleton-combinatorial Hall: four generic true kernels
with 3 dense classes and 1 singleton; exact N=19 for 9 root / 8 root sample charts."""
from replay_common import *
from native_global_balance_joint_exact import Gp
from math import gcd
import subprocess,tempfile,json
G=tuple(tuple(c)for c,r in Gp)
def im(v,g):return mask(g[i]for i in bits(v))
D={tuple(r):i for i,r in enumerate(Smat)}
GA=[]
for g in G:
 pg=tuple(D[tuple(dict(zip(g,r))[i]for i in range(30))]for r in Smat)
 assert all(tuple(A[g[j]][pg[i]]for i in range(32))in (tuple(A[j]),tuple(-x for x in A[j]))for j in range(30))
 GA.append((g,pg))
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
W=[(E,Z)for E,Z,m in json.loads((FROZEN/'rank5_all_real_graph_zeros.json').read_text())if m[0][-1]==20];assert len(W)==12
def vertex(E,Z):return tuple((mask(k for k,v in enumerate(E)if j in v),b)for j,b in enumerate(Z))
def eqv(p,g,r):return tuple(sorted((im(x,g),im(z,r))for x,z in p))
L={tuple(sorted(vertex(E,Z))):(E,Z)for E,Z in W};k=min(L);E,Z=L[k];Vt=vertex(E,Z)
assert {eqv(Vt,g,r)for g,r in GA}==set(L)
stab=[(g,r)for g,r in GA if eqv(Vt,g,r)==k];assert len(stab)==12
Vs=[i for i,(v,z)in enumerate(Vt)if v.bit_count()>=2];assert len(Vs)==14
r0={p:i for i,p in enumerate(Vt)}
B0=[min({r0[im(Vt[b][0],g),im(Vt[b][1],r)]for g,r in stab})for b in Vs];b0=tuple(sorted({Vs.index(b)for b in B0}))
P0=[p for p,a in enumerate(E)if not all(z in Vs for z in a)]
assert len(P0)==6
Hh=[];Gin=[]
for j,(a,b)in enumerate(E):
 Gin.append(mask(Vs.index(u)for u in (a,b)if u in Vs))
 Hh.append(1<<(14+P0.index(j))if j in P0 else (1<<Vs.index(a))|(1<<Vs.index(b)))
assert len(Hh)==len(Gin)==30
D0=[(((1<<32)-1)^Z[v])for v in Vs]+[mask(i for i,x in enumerate(S[j])if x!=O)for j in P0]
print('physical slope W20 one verified H3 orbit',len(L),'baseline inventory',len(D0),'b reps',b0,flush=True)
P=set()
sets={mask(J)for J in combinations(range(30),3)}
for J in combinations(range(30),3):
 z=ker([V[j]for j in J])[0];P.add(normalized(z))
for z in P:
 U=[j for j,x in enumerate(V)if dot(z,x)==O]
 for k in (4,5):
  if len(U)>=k:sets.update(mask(J)for J in combinations(U,k))
print('complete physical coplanar sets size3/4/5',Counter(x.bit_count()for x in sets),flush=True)
def canon(X):
 X=[(*z,-sum(z))for z in X]
 def prim(a):
  h=gcd(*a);return tuple(x//h for x in a)
 return min(tuple(sorted(prim(tuple(s*a[j]for j in pi)+(s*a[3],))for a in X))for pi in permutations(range(3))for s in (1,-1))
T=defaultdict(set)
for r in (0,1,2):
 F=R/('t10_s3_four_singleton_8root_candidates.dat','t10_s3_four_singleton_9root.log','t10_s3_four_singleton_7root_candidates.dat')[r]
 for l in F.open():
  if not l.startswith('C '):continue
  t,n,*w=map(int,l.split()[1:]);v=w[4:];assert len(v)==30 and 19<=n<=21
  T[n,r].add(canon(list(zip(v[::3],v[1::3],v[2::3]))))
print('exact residual chart dedup (N,#root9 flag)',{k:len(v)for k,v in T.items()},flush=True)

def cr(a,b):return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2]for i in range(3))
def det(a,b,c):return sum(x*y for x,y in zip(cr(a,b),c))
def same(a):return all(x>0 for x in a)or all(x<0 for x in a)
def circs(X):
 V=[x[:3]for x in X];B0=((1,0,0),(0,1,0),(0,0,1))
 for l in (2,3,4):
  for U in combinations(range(10),l):
   Z=[V[i]for i in U]
   if l==2:
    a,b=Z;ok=not any(cr(a,b)) and sum(x*y for x,y in zip(a,b))<0
   elif l==3:
    a,b,c=Z;ok=False
    if det(a,b,c)==0:
     for x in B0:
      if det(a,b,x):
       ok=same((det(b,c,x),-det(a,c,x),det(a,b,x)));break
   else:
    a,b,c,d=Z;ok=same((det(b,c,d),-det(a,c,d),det(a,b,d),-det(a,b,c)))
   if ok:yield mask(U)
S0=[]
for r in (0,1,2):
 for X in sorted(T[19,r]):
  A0=[mask(i for i,x in enumerate(v)if x==0)for v in X];C=list(circs(X));assert len(C)==19
  F=[]
  for q in C:
   b=15
   for j in bits(q):b&=A0[j]
   F.append(b)
  S0.append((r,A0,C,F))
I=[len(S0)]
for r,A0,C,F in S0:I.extend([r,*A0,*C,*F])
# Endpoint squares through b and optional fifth b-incidence will be checked by exact graph IDs; coflow by underlying native K6.
I.extend([*(u for e in K for u in e),len(b0),*b0,*Hh,*Gin,*D0,*[mask(i for i,x in enumerate(a)if x>0)for a in A],*[mask(i for i,x in enumerate(a)if x<0)for a in A],len(sets),*sorted(sets)])
with tempfile.TemporaryDirectory(prefix='ico_four_singleton_w20_')as d:
 exe=R/'t10_four_singleton_w20_saturated.cpp'
 out=Path(d)/'go';subprocess.run(['g++','-std=c++17','-O3','-march=native',exe,'-o',out],check=True)
 with(R/'t10_four_singleton_w20_saturated_candidates.dat').open('w')as w:
  subprocess.run([out],input=' '.join(map(str,I))+'\n',text=True,stdout=w,check=True)

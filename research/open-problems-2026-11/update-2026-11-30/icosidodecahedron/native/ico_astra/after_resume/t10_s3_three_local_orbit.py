from real_rays import *
from original_eleven_cone_game import A
from itertools import permutations,product
from collections import Counter,defaultdict
import json,tempfile,subprocess,sys
w=int(sys.argv[1]); assert w in (20,22)
n=int(sys.argv[2]);assert n in range(w-1,26)
rev='--reverse' in sys.argv[3:]; extra='--tight' not in sys.argv[3:]
if w==20:from t10_s3_three_w20_saturated import G as symG
else:from t10_s3_three_w22_saturated import G as symG
assert len(symG)==1
X0=json.loads((P/'t10_s3_three_direction_refined.json').read_text())
X=defaultdict(set)
def pm(z,p):return sum(1<<p[j]for j in range(10)if z>>j&1)
for typ in ('inside','outside'):
 for i,T,P2,P3,P4,V in json.loads((P/f't10_s3_three_gale_{typ}_circuits.json').read_text()):
  if len(P2)+len(P3)+len(P4)!=n:continue
  if not extra and sorted(T) not in ([2,4,4],[3,3,4]):continue
  a,b,m,U=X0[i]
  r=[1<<j for j,u in enumerate(a)for _ in range(sum(u))]+[7^(1<<j)for j,u in enumerate(b)for _ in range(u)]
  r+=[7]*(10-len(r));Q=tuple(P2+P3);R=tuple(P4)
  T0=tuple(sorted(T))
  for gg in permutations(range(3)):
   if tuple(T[gg.index(k)] for k in range(3))!=T0:continue
   rr=[sum(1<<gg[i]for i in range(3)if h>>i&1)for h in r]
   if rev:X[T0].add((tuple(rr),tuple(reversed(Q)),tuple(reversed(R))));continue
   G=[[j for j,k in enumerate(rr)if k==s]for s in range(1,8)]
   L=tuple(sorted(rr)); canon=min((tuple(sorted(pm(q,pp)for q in Q)),tuple(sorted(pm(q,pp)for q in R)))for I in product(*(tuple(permutations(g))for g in G))for U in [sum(I,())]for pp in [[U.index(j)for j in range(10)]])
   X[T0].add((L,*canon))
print('scope patterns',w,n,'raw-short templates by T',dict(sorted((t,len(k))for t,k in X.items())),flush=True)
S,_=data0();SR=[sum(1<<i for i,z in enumerate(x)if z!=O)for x in zip(*S)]
E,Z,roots=symG[0];E=[tuple(e)for e in E];d=Counter(i for e in E for i in e)
J=sorted(i for i,u in d.items()if u>=2)
h=[((1<<32)-1)^Z[i]for i in J]
M=[(1<<J.index(a)if a in J else 0)|(1<<J.index(b)if b in J else 0)for a,b in E]
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
F0=json.loads((P/'t10_s3_pure_coplanar_sets.json').read_text());F=sorted({j for v in F0.values()for j in v})
from native_global_balance_joint_exact import Gp
Y=[tuple(a)for a in S]; Y0={r:i for i,r in enumerate(Y)}; O0=[]
def perm(a,c):return sum(1<<c[j]for j in range(len(c))if a>>j&1)
def fp(E,Z):return [(sum(1<<j for j,(a,b)in enumerate(E)if i in (a,b)),z)for i,z in enumerate(Z)]
Z0=fp(E,Z);Z1=set(Z0); assert len(Z0)==len(Z1)
for cp,_ in Gp:
 rp=[]
 for yy in Y:
  v=[O]*30
  for i,a in enumerate(yy):v[cp[i]]=a
  rp.append(Y0[tuple(v)])
 for j in range(30):
  u=tuple(A[cp[j]][rp[i]]for i in range(32));v=tuple(A[j]);assert u==v or u==tuple(-a for a in v)
 K0=[(perm(x,cp),perm(z,rp))for x,z in Z0]
 if set(K0)==Z1:O0.append((cp,K0))
L0=[[c for c,fp0 in O0 if fp0[b]==Z0[b]]for b in roots]
print('exact A-row signed physical orbit stabilizers',len(O0),[len(o)for o in L0],flush=True)
I=[*(x for r in A for x in r),*(x for q in K for x in q),w,n,len(J),len(roots),*(J.index(b)for b in roots),len(F),*F,*h,*M,*SR]
for o in L0:I.extend((len(o),*(perm(f,c)for c in o for f in F)))
I.append(len(X))
for t,L in sorted(X.items()):
 L=sorted(L);I.extend((*t,len(L)))
 for u,q,l in L:I.extend((*u,len(q),*q,len(l),*l))
stem=f't10_s3_three_w{w}_n{n}_orbit'+('_reverse'if rev else '')+('_tight'if not extra else '')
with tempfile.TemporaryDirectory(prefix='ico_three_local_')as d:
 exe=Path(d)/'go';subprocess.run(['g++','-O3','-march=native',*(['-DEULER_REVERSE']if rev else []),P/'t10_s3_three_local_orbit.cpp','-o',exe],check=True)
 with (P/f'{stem}_candidates.dat').open('w')as f:
  subprocess.run([exe,*(a for a in sys.argv[3:]if not a.startswith('--'))],input=' '.join(map(str,I))+'\n',text=True,stdout=f,check=True)

from real_rays import *
from original_eleven_cone_game import A
from itertools import permutations,product
from collections import Counter,defaultdict
import json,tempfile,subprocess,sys
w=int(sys.argv[1]);assert w in (20,22)
rev='--reverse' in sys.argv[2:]
suf='_reverse' if rev else ''
N=w
if w==20:from t10_s3_three_w20_saturated import G as symG
else:from t10_s3_three_w22_saturated import G as symG
assert len(symG)==1
X0=json.loads((P/'t10_s3_three_direction_refined.json').read_text())
ALL=(1<<32)-1; X=defaultdict(set)
def pm(z,p):return sum(1<<p[j]for j in range(10)if z>>j&1)
for typ in ('inside','outside'):
 for i,T,P2,P3,P4,V in json.loads((P/f't10_s3_three_gale_{typ}_circuits.json').read_text()):
  if len(P2)+len(P3)+len(P4)!=N:continue
  a,b,m,U=X0[i]
  r=[1<<j for j,u in enumerate(a)for _ in range(sum(u))]+[7^(1<<j)for j,u in enumerate(b)for _ in range(u)]
  r+=[7]*(10-len(r));Q=tuple(P2+P3+P4)
  scopes=[]
  for q in Q:
   zz=0
   for j,k in enumerate(r):
    if q>>j&1:zz|=k
   scopes.append(7^zz)
  sc=tuple(scopes.count(m)for m in range(1,8))
  G=[[j for j,k in enumerate(r)if k==s]for s in range(1,8)]
  L=tuple(sorted(r)); canon=min(tuple(sorted(pm(q,pp)for q in Q))for I in product(*(tuple(permutations(g))for g in G))for U in [sum(I,())]for pp in [[U.index(j)for j in range(10)]])
  X[sc].add((tuple(r),tuple(reversed(Q))) if rev else (L,canon))
print('n2 exact source incidence templates per short count:',list(map(len,X.values())),flush=True)
S,_=data0();SR=[sum(1<<i for i,z in enumerate(x)if z!=O)for x in zip(*S)]
Y=[[E,Z]for E,Z,m in json.loads((P/'rank5_all_real_graph_zeros.json').read_text())if m[0][-1]==w]
# The one-spare budget still forces ALL potential shared endpoints.
for E,Z in Y:
 d=Counter(i for e in E for i in e);U=sorted(i for i,v in d.items()if v>=2);J=[1<<U.index(a)|1<<U.index(b)for a,b in E if a in U and b in U]
 assert [b for b in range(1<<len(U))if sum(b&m==m for m in J)-b.bit_count()>=29-w]==[(1<<len(U))-1]
E,Z,roots=symG[0];assert [E,Z]in Y
E=[tuple(e)for e in E];de=Counter(a for e in E for a in e)
sh=[a for a in sorted(de)if de[a]>=2]; sr=[j for j,(a,b)in enumerate(E)if a not in sh or b not in sh];assert len(sr)+len(sh)==w
H0=[ALL^Z[i]for i in sh];H1=H0+[SR[j]for j in sr];L1=H0+[(SR[j]&~(H0[sh.index(a)]if a in sh else 0)&~(H0[sh.index(b)]if b in sh else 0))for j in sr for a,b in [E[j]]]
M=[((1<<(len(sh)+sr.index(j)))if j in sr else((1<<sh.index(a))|(1<<sh.index(b))))for j,(a,b)in enumerate(E)]
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
F0=json.loads((P/'t10_s3_pure_coplanar_sets.json').read_text());F=sorted({j for v in F0.values()for j in v})
I=[*(x for r in A for x in r),*(x for q in K for x in q),w,len(sh),len(roots),*(sh.index(b)for b in roots),len(F),*F,*H1,*L1,*M,*SR]
for b in roots:I.append(sum(1<<j for j,e in enumerate(E)if b in e))
I.append(len(X))
for sc in sorted(X):
 L=sorted(X[sc]);I.extend((*sc,len(L),*(x for f,c in L for x in (*f,*c))))
(P/f't10_s3_three_w{w}_spare{suf}.in').write_text(' '.join(map(str,I))+'\n')
with tempfile.TemporaryDirectory(prefix='ico_three_one_spare_')as d:
 exe=Path(d)/'go';subprocess.run(['g++','-O3','-march=native',*(['-DEULER_REVERSE'] if rev else []),P/'t10_s3_three_spare.cpp','-o',exe],check=True)
 with (P/f't10_s3_three_w{w}_spare{suf}_candidates.dat').open('w')as f:
  subprocess.run([exe,*(a for a in sys.argv[2:] if a!='--reverse')],input=' '.join(map(str,I))+'\n',text=True,stdout=f,check=True)

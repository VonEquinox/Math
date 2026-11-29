from real_rays import *
from original_eleven_cone_game import A
from itertools import permutations,product
from collections import defaultdict,Counter
import json,subprocess,tempfile,sys
ALL=(1<<32)-1
X0=json.loads((P/'t10_s3_three_direction_refined.json').read_text())
X=[]
for typ in ('inside','outside'):
 for ix,T,P2,P3,P4,U in json.loads((P/f't10_s3_three_gale_{typ}_circuits.json').read_text()):
  if len(P2)+len(P3)+len(P4)!=25:continue
  assert not P2 and sorted(T)==[2,4,4] and len(P3)==10 and len(P4)==15
  a,b,m,U0=X0[ix]
  r=[1<<j for j,Z in enumerate(a)for _ in range(sum(Z))]+[7^(1<<j)for j,n in enumerate(b)for _ in range(n)]
  r+=[7]*(10-len(r));X.append((T,r,P3,P4))
n=0;Q=set()
def pm(t,p):return sum(1<<p[j]for j in range(10)if t>>j&1)
for T,r,P3,P4 in X:
 for tp in permutations(range(3)):
  if T[tp.index(0)]!=2:continue
  ctl=lambda k:sum(1<<tp[j]for j in range(3)if k>>j&1)
  r0=[ctl(k) for k in r]
  D=[tuple(j for j,k in enumerate(r0)if k==i)for i in range(1,8)]
  L=tuple(sorted(r0))
  C0=[]
  for J in product(*(tuple(permutations(q)) for q in D)):
   t=tuple(j for q in J for j in q); pp=[t.index(j) for j in range(10)]
   a=tuple(sorted(pm(k,pp)for k in P3));b=tuple(sorted(pm(k,pp)for k in P4))
   C0.append((L,a,b))
  Q.add(min(C0))
print('canonical exact N25 support tables with two cliques and antipodal kernel',len(Q),flush=True)
X=sorted(Q)
S,_=data0();SR=[sum(1<<i for i,z in enumerate(x)if z!=O)for x in zip(*S)]
E0=[e for e,meta in json.loads((P/'rank5_all_real_graphs.json').read_text())if meta[0][-1]==26]
Gs=defaultdict(list)
for E,Z,m in json.loads((P/'rank5_all_real_graph_zeros.json').read_text()):
 if m[0][-1]==26:Gs[E0.index(E)].append(Z)
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
cases=[]
for l in (P/'t10_s3_three_w26_saturated_candidates.dat').open():
 i,V,b,x,y,z=map(int,l.split())
 e=E0[i];ds=sum(1<<j for j,(a,c)in enumerate(e)if ((1<<a)|(1<<c))&V==((1<<a)|(1<<c)))
 k0=[j for j in range(30)if not ds>>j&1]
 k1=[v for v in range(32)if V>>v&1]
 assert len(k0)==12 and len(k1)==14 and b in k1
 for Z in Gs[i]:
  R=[ALL^Z[v]for v in k1]
  M=R+[SR[j]&~sum(0 for _ in ()) for j in k0];M=R+[(SR[j]&~(R[(k1.index(a))] if a in k1 else 0)&~(R[(k1.index(c))] if c in k1 else 0))for j in k0 for a,c in [e[j]]]
  P0=R+[SR[j]for j in k0]
  assert len(M)==len(P0)==26
  masks=[]
  for f in (x,y,z):
   A0=B0=0
   for j,(a,c)in enumerate(e):
    if not f>>j&1:continue
    t=0
    for u in (a,c):
     if u in k1 and u!=b:t|=1<<k1.index(u)
    A0|=t
    if ds>>j&1:B0|=t
    else:
     t=1<<(14+k0.index(j));A0|=t;B0|=t
   masks.extend((A0,B0))
  cases.append((i,x,y,z,k1.index(b),*masks,*P0,*M))
cases=sorted(set(cases))
I=[*(x for r in A for x in r),*(x for e in K for x in e),len(X)]
for a,b,c in X:I.extend((*a,*b,*c))
I.extend((len(cases),*(x for r in cases for x in r)))
print('real full width26 physical support truth states',len(cases),flush=True)
(P/'t10_s3_three_w26_strong_inputs.json').write_text(json.dumps(dict(T=X,C=cases),separators=(',',':'))+'\n')
with tempfile.TemporaryDirectory(prefix='ico_26_actual_matrix_')as d:
 exe=Path(d)/'go';subprocess.run(['g++','-O3','-march=native',P/'t10_s3_three_w26_large_only.cpp','-o',exe],check=True)
 with (P/'t10_s3_three_w26_large_only_candidates.dat').open('w')as f:
  subprocess.run([exe,*sys.argv[1:]],input=' '.join(map(str,I))+'\n',text=True,stdout=f,check=True)

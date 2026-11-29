from real_rays import *
from original_eleven_cone_game import A
from itertools import permutations,product
from collections import Counter,defaultdict
import json,tempfile,subprocess,sys
P0,json0=P, json.loads((P/'t10_s3_three_direction_refined.json').read_text())
ALL=(1<<32)-1
X=defaultdict(set)
def pm(z,p):return sum(1<<p[j]for j in range(10)if z>>j&1)
for phase in ('inside','outside'):
 for ix,T,P2,P3,P4,U in json.loads((P/f't10_s3_three_gale_{phase}_circuits.json').read_text()):
  if len(P2)+len(P3)+len(P4)!=21:continue
  a,b,m,U0=json0[ix]
  r=[1<<i for i,c in enumerate(a)for _ in range(sum(c))]+[7^(1<<i)for i,c in enumerate(b)for _ in range(c)]
  r+=[7]*(10-len(r));Q=tuple(P2+P3+P4)
  scopes=[]
  for q in Q:
   zz=0
   for i,s in enumerate(r):
    if q>>i&1:zz|=s
   scopes.append(7^zz)
  sc=tuple(scopes.count(m)for m in range(1,8))
  L=tuple(sorted(r));G=[[j for j,k in enumerate(r)if k==s]for s in range(1,8)]
  X[sc].add(min((L,tuple(sorted(pm(k,pp)for k in Q)))for I in product(*(tuple(permutations(g))for g in G))for q in [sum(I,())]for pp in [[q.index(j)for j in range(10)]]))
X=[sorted(X[s])for s in sorted(X)]
print('exact source incidence templates per short count:',list(map(len,X)),flush=True)
S,_=data0();SR=[sum(1<<i for i,z in enumerate(x)if z!=O)for x in zip(*S)]
Y=[[E,Z]for E,Z,m in json.loads((P/'rank5_all_real_graph_zeros.json').read_text())if m[0][-1]==22]
from t10_s3_three_w22_saturated import G as symG
E,Z,roots=symG[0];Y.index([E,Z]);gs=[]
E=[tuple(e)for e in E];de=Counter(a for e in E for a in e)
sh=[a for a in sorted(de)if de[a]>=2]; sr=[j for j,(a,b)in enumerate(E)if a not in sh or b not in sh]; assert len(sh)==12 and len(sr)==10
H0=[ALL^Z[i]for i in sh];H1=H0+[SR[j]for j in sr];L1=H0+[(SR[j]&~(H0[sh.index(a)]if a in sh else 0)&~(H0[sh.index(b)]if b in sh else 0))for j in sr for a,b in [E[j]]]
M=[((1<<(12+sr.index(j)))if j in sr else((1<<sh.index(a))|(1<<sh.index(b))))for j,(a,b)in enumerate(E)]
C=[]
for l in (P/'t10_s3_three_w22_saturated_candidates.dat').read_text().splitlines():
 i,b,s,*F=map(int,l.split());assert i==0
 Q=[0]*3
 for k,f in enumerate(F):
  for j in range(30):
   if f>>j&1:Q[k]|=M[j]
  Q[k]&=~(1<<sh.index(b))
 C.append((sh.index(b),s,*F,*Q))
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
I=[*(x for r in A for x in r),*(x for e in K for x in e),*H1,*L1,len(X)]
for X0 in X:I.extend((len(X0),*(x for a,b in X0 for x in (*a,*b))))
I.extend((len(C),*(x for a in C for x in a)))
(P/'t10_s3_three_w22_strong_inputs.json').write_text(json.dumps(dict(G=[E,Z,roots],hi=H1,lo=L1,T=X,C=C),separators=(',',':'))+'\n')
with tempfile.TemporaryDirectory(prefix='ico_w22_actual_')as d:
 exe=Path(d)/'go';subprocess.run(['g++','-O3','-march=native',P/'t10_s3_three_w22_strong.cpp','-o',exe],check=True)
 with (P/'t10_s3_three_w22_strong_candidates.dat').open('w')as f:
  subprocess.run([exe,*sys.argv[1:]],input=' '.join(map(str,I))+'\n',text=True,stdout=f,check=True)

"""Physical face rank filter for exactly three independent true failure
directions. All H3 target permutations verified, all local signed planes
enumerated; no actual raw positivity inferred from mere permission."""
from real_rays import *
from original_eleven_cone_game import A
from native_global_balance_joint_exact import Gp
from native_graph_k5_planar_truecircuits import rec
from itertools import permutations,combinations
import json,subprocess,tempfile
F0=json.loads((P/'t10_s3_pure_coplanar_sets.json').read_text())
F=sorted({y for x in F0.values()for y in x})
Raw=json.loads((P/'t10_s3_three_direction_refined.json').read_text())
Gids={int(l.split()[0])for l in (P/'t10_s3_three_native_match_candidates.dat').open()}
S,_=data0();SR=[sum(1<<i for i,v in enumerate(c)if v!=O)for c in zip(*S)]
K=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
idx={x:i for i,x in enumerate(F)}
def pm(x,g):return sum(1<<g[j]for j in range(30)if x>>j&1)
@lru_cache(None)
def local(c0,c1,n):
 # Tags 0,1 are the known shared coordinate directions; tag2 is
 # an exclusive slot lying only in this failure kernel plane.
 m=sum(c0)+sum(c1)+n;U=set()
 assert 2<=m<=5
 for k in range(1,m+1):
  for C in rec(k,m):
   if max(sum(d)for d in C)>4:continue
   for i in ([-1]if sum(c0)==0 else [i for i,u in enumerate(C)if tuple(sorted(u))==c0]):
    for j in ([-1]if sum(c1)==0 else [j for j,u in enumerate(C)if tuple(sorted(u))==c1]):
     if i==j and i>=0:continue
     t=[(a,b,0 if a==i else 1 if a==j else 2)for a,(p,q)in enumerate(C)for b,v in [(1,p),(-1,q)]for _ in range(v)]
     s=[]
     for x,y in combinations(t,2):
      if x[0]==y[0]and x[1]!=y[1]:s.append(1<<x[2])
     for x,y,z in combinations(t,3):
      if x[0]<y[0]<z[0]and x[1]==z[1]!=y[1]:s.append((1<<x[2])|(1<<y[2])|(1<<z[2]))
     U.add((len(s),tuple(sorted(set(s)))))
 return sorted(U)
R0=[(E,[~x&((1<<32)-1)for x in Z])for E,Z,d in json.loads((P/'rank5_all_real_graph_zeros.json').read_text())if d[0][-1]<30]
R=sorted({R[i]for E,R in R0 for i in range(len(R))if sum(i in e for e in E)>=2})
assert len(R)<=62
(P/'t10_s3_three_cal_roots.json').write_text(json.dumps(R,separators=(',',':'))+'\\n')
I=[*(x for r in A for x in r),*(x for q in K for x in q),*SR,len(R),*R]
I.append(len(Gids))
for i in sorted(Gids):
 a,b,T,U=Raw[i]
 I.extend((i,*(sum(u)for u in a),*b,10-sum(map(sum,a))-sum(b)))
 for q,(h,j) in enumerate(((1,2),(0,2),(0,1))):
  L=local(tuple(a[h]),tuple(a[j]),b[q])
  I.append(len(L))
  for n,s in L:I.extend((n,sum(1<<v for v in s)))
R=[tuple(map(int,v.split()))for v in (P/'t10_s3_three_raw_domains_candidates.dat').open()]
I.extend((len(R),*(x for r in R for x in r)))
print('exact scalar pure coplanar targets',len(F),'at most live signed envelopes',len(Gids),flush=True)
with tempfile.TemporaryDirectory(prefix='ico_three_raw_')as d:
 exe=Path(d)/'go';subprocess.run(['g++','-O3','-march=native',P/'t10_s3_three_cover_modes.cpp','-o',exe],check=True)
 with (P/'t10_s3_three_cover_modes_candidates.dat').open('w')as g:
  subprocess.run([exe],input=' '.join(map(str,I))+'\n',text=True,stdout=g,check=True)

"""Push exact concurrent-dense, transverse-pair 528 circuit charts through real W20
inventories; group-specific common K6 divergence, positive-support Hall."""
from replay_common import *
from native_global_balance_joint_exact import Gp
import argparse,json,subprocess,tempfile
from fractions import Fraction as F
cli=argparse.ArgumentParser()
cli.add_argument('--circuits',type=int,choices=[19,20])
Acli=cli.parse_args()
tag=f'_N{Acli.circuits}' if Acli.circuits is not None else ''
Fsrc=R/'t10_s3_concurrent_dense_transverse_charts.py'
p0=Fsrc.read_text()
Q=(R/'t10_four_singleton_w20_saturated.py').read_text()
exec(Q[Q.index('G=tuple'):Q.index('P=set()')])
exec(Q[Q.index('P=set()'):Q.index('def canon')])
exec(p0[p0.index('def det2'):p0.index('N=Counter();T=Counter();out=')])
R0=[mask(i for i,x in enumerate(z)if x!=O)for z in S]
full=[]
def C0(t,s,a,z,p):
 L=corr(t,s)
 SS=[3,12,48]+[mask(l)for l in L[3:]]
 two=[((1<<i)|(1<<j))for i in range(p)for j in range(p,3)]
 more=[]
 for j,S0 in enumerate(SS):
  c=S0<<3
  h=z[j]
  if not h:more.append(c);continue
  if h>0:more.extend(c|(1<<i)for i in range(p,3))
  if h<0:more.extend(c|(1<<i)for i in range(p))
 for L in combinations(range(7),4):
  m=mask(L);V0=[i for i,k in enumerate(SS)if m&k==k]
  if len(V0)==2 and (SS[V0[0]]|SS[V0[1]])==m and z[V0[0]]*z[V0[1]]==-1:more.append(m<<3)
 cc=tuple(sorted(two+more)); assert len(cc)==len(set(cc))
 am=tuple([7]*3+[ ((1<<(i//2))if i<6 else 0) | (8 if i not in a else 0) for i in range(7)])
 return am,cc
C01=json.loads((R/'t10_s3_concurrent_dense_transverse_refined_coarse.json').read_text())
D=set()
for i,s,a,H0,p,n,sh in ((r[0],r[1],r[2],r[3],r[4],r[5],None)for r in C01):
 am,cc=C0((F(-1),F(1,2),F(2))[i],s,a,H0,p);assert len(cc)==n
 D.add((n,am,cc))
# Exact same physical problem permutes the 3 dense labels. Use this optional
# symmetry only on simultaneous raw labels and all their circuit supports.
def permute(n,am,cc,u):
 # u: order of the three dense groups in the actual new labels; ell and exterior fixed.
 w=(0,1,2,*(x for j in u for x in (3+2*j,4+2*j)),9)
 s={j:i for i,j in enumerate(w)}
 b={j:i for i,j in enumerate(u)};b[3]=3
 return n,tuple(mask(b[j]for j in bits(am[i]))for i in w),tuple(sorted(mask(s[j]for j in bits(z))for z in cc))
D={min(permute(n,am,cc,p)for p in permutations(range(3)))for n,am,cc in D}
print('distinct exact complete circuit+kernel scope abstract charts',Counter(n for n,a,c in D),flush=True)
X=[]
for h,am,cc in sorted(D):
 caps=[]
 for m in cc:
  b=15
  for j in bits(m):b&=am[j]
  caps.append(b)
 ls=[sum(bool(p>>i&1)for p in caps)for i in range(4)];assert ls[-1]==2 and min(ls[:3])>=3
 X.append((h,am,cc,tuple(caps),ls))
# The sole W20 graph orbit. N=19/20 uniquely requires all 14 shared endpoints.
assert len(D0)==20 and len(Vs)==14
N=[len(X)]
for i,(n,am,cc,caps,ls) in enumerate(X):N.extend((n,i,*ls,*am,*cc,*caps))
N.extend((*(a for e in K for a in e),len(sets),*sorted(sets),*[mask(i for i,x in enumerate(a)if x>0)for a in A],*[mask(i for i,x in enumerate(a)if x<0)for a in A],*R0))
Z=json.loads((R/'t10_concurrent_w20_additive_rectangles.json').read_text());N.append(len(Z))
for j,f,D in Z:N.extend([j,len(D),*(mask(a)for u in D for a in u)])
Ns=(19,20) if Acli.circuits is None else (Acli.circuits,)
N.append(len(Ns))
for n in Ns:
 N.extend((20,n,n-19,20,14,len(b0),*b0,*Hh,*Gin,*D0))
with tempfile.TemporaryDirectory(prefix='ico_three_concurrent_')as d:
 p=Path(d)/'go';subprocess.run(['g++','-std=c++17','-O3','-march=native',R/'t10_concurrent_dense_pairbudget.cpp','-o',p],check=True)
 with(R/f't10_concurrent_dense_pairbudget{tag}_candidates.dat').open('w')as f:
  subprocess.run([p],input=' '.join(map(str,N))+'\n',text=True,stdout=f,check=True)
(R/f't10_concurrent_dense_pairbudget{tag}_raw_profiles.json').write_text(json.dumps(X,separators=(',',':'))+'\n')

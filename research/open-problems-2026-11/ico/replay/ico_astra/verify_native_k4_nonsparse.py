"""Independent end to end: recover all Gamma extreme supports by the separate rank-based double description, recover each primitive ray from the unique null vector on that support, eliminate physically single-column rays, solve all 30 restricted coefficient columns, regenerate the exact refinement CNF, and DRAT-verify archived proof. No first-pass ray coordinates or rectangle atlas consulted."""
from pathlib import Path
from math import gcd,lcm
from functools import reduce
from itertools import combinations
from fractions import Fraction
from collections import Counter
import sys,subprocess,json,gzip,tempfile,hashlib,shutil
import sympy as sp
from refined_cnf import load,encode
from residual_screen import sign
h=Path(__file__).resolve().parent;t=h/'nativeGraph'
def run(proof):
 m=32076336;F=json.load((h.parent/'ico_mining/ico_exact.json').open())['facets'];A=sp.Matrix([[(1 if len(f)==3 else -1)if j in f else 0 for f in F]for j in range(30)]);H=A[[j for j in range(30)if not m>>j&1],:];assert H.shape==(18,32)
 ed=json.load((h/'ten_nine/k6Native.json').open())['edge'];GG=[list(map(int,r.split()))for r in(h/'eleven_native/H3target.dat').open()];allk={sum(1<<j for j,(a,b)in enumerate(ed)if a in C and b in C)for C in combinations(range(6),4)};assert len(allk)==15 and {sum(1<<p[j]for j in range(30)if m>>j&1)for p in GG}==allk
 with tempfile.TemporaryDirectory(prefix='k4_independent')as d:
  dd=Path(d)/'dd';subprocess.run(['g++','-O2',h/'gamma_extreme_rank.cpp','-o',dd],check=True);q=subprocess.run([dd],input=f'{H.rows} '+' '.join(map(str,H))+'\n',capture_output=True,text=True,check=True);n,_,_,*su=map(int,q.stdout.split());assert n==20==len(set(su));R=[]
  for s in sorted(su):
   idx=[i for i in range(32)if s>>i&1];ker=H[:,idx].nullspace();assert len(ker)==1;v=ker[0];p0=lcm(*(int(a.q)for a in v));v=[int(a*p0)for a in v];d0=reduce(gcd,v);v=[a//d0 for a in v];v=[a if v[0]>0 else -a for a in v];assert min(v)>0;u=[0]*32
   for i,x in zip(idx,v):u[i]=x
   R.append(u)
  R=sp.Matrix(R).T;S=load(False);bad=set();can=[]
  for j in range(30):can.append({k for k in range(20)if all(not R[i,k] for i in range(32)if S[i][j]==(0,0))})
  bad={k for k in range(20)if sum(k in u for u in can)<=1};assert len(bad)==2;deadcols=[tuple(i for i,y in enumerate(can)if k in y)for k in bad];assert sorted(deadcols)==[(13,),(22,)]
  coeff=[[None]*30 for _ in range(20)];hrs=Counter()
  for j,y in enumerate(can):
   Y=sorted(y-bad);rk=R[:,Y];assert rk.rank()==len(Y);a,b=zip(*(S[i][j]for i in range(32)));wa=rk.gauss_jordan_solve(sp.Matrix(a))[0];wb=rk.gauss_jordan_solve(sp.Matrix(b))[0];assert rk*wa==sp.Matrix(a)and rk*wb==sp.Matrix(b);Q=dict(zip(Y,zip(wa,wb)))
   for k in range(20):
    v=tuple(Fraction(x)for x in Q.get(k,(0,0)));assert sign(v)>=0 and all(x.denominator==1 for x in v);coeff[k][j]=tuple(int(x)for x in v)
   hrs[len(y),len(y)-R[:,sorted(y)].rank()]+=1
  Z=json.load((t/'K4forced18.json').open());V=[[tuple(x)for x in r]for r in Z['S']];assert Counter(tuple(r)for k,r in enumerate(coeff)if k not in bad)==Counter(tuple(r)for r in V)
  an=Z['A'];assert len(an)==9 and all(V[i][j]!=(0,0)for i,j in an)and all(V[i][l]==(0,0) or V[k][j]==(0,0)for(i,j),(k,l)in combinations(an,2));print('PASS independent physical 15 K4 targets, all 20 Gamma supports via fresh rank adjacency and primitive rays reconstructed solely from balance kernels; fixed-face census',dict(hrs),'two truly singleton-only rays on original target columns',sorted(deadcols),'; all 30 true coefficients over Q(phi), exact archived 18x30 matrix agrees under actual ray correspondence.',flush=True)
  if not proof:return
  cn=Path(d)/'k4.cnf';pf=Path(d)/'k4.pf';encode(V,11,cn,an,True,True,False);assert hashlib.sha256(cn.read_bytes()).hexdigest()=='853c2e1e6f8a7be1c9e788ecb012d7a185ec65e45329ec13f02b37bb7071967b'
  with gzip.open(t/'K4.drat.gz','rb')as a,pf.open('wb')as b:shutil.copyfileobj(a,b)
  dt=Path(d)/'drat-trim';subprocess.run(['cc','-O2',h.parent/'ico_mining/external/Cadical/test/cnf/drat-trim.c','-o',dt],check=True);r=subprocess.run([dt,cn,pf],text=True,capture_output=True,check=True);assert 's VERIFIED'in r.stdout;print(r.stdout[-310:]);print('PASS any unrestricted true width-eleven factorization has genuine native K6 failure rows meeting at least FIVE of the six nodes. General width eleven still unresolved.',flush=True)
if __name__=='__main__':run('--fast'not in sys.argv)

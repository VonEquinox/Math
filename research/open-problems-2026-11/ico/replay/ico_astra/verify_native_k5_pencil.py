"""K5 misses one of six K6 nodes. Independently reproduce the completely fixed 24x30 coefficient lift by extreme SUPPORT-only DD and primitive-kernel reconstruction, verify the antipodal matrix symmetry, and check the width-nine deleted-shore DRAT if requested. This is not a claim that K5 is ruled out."""
from verify_native_k4_nonsparse import h,t
from refined_cnf import load,encode
from residual_screen import sign,div,matrix_rank
from fractions import Fraction
from math import lcm,gcd
from itertools import combinations
from functools import reduce
from collections import Counter
from pathlib import Path
import tempfile,subprocess,sympy as sp,sys,hashlib,gzip,shutil,json
def run(deep):
 Z=json.load((t/'forced233699955_1.json').open());V=[[tuple(q)for q in r]for r in Z['S']];c=Z['columns'];assert sorted(c)==list(range(30));I=json.load((h.parent/'ico_mining/ico_exact.json').open());vv=I['vertices'];anti=[vv.index([[-a,-b]for a,b in u])for u in vv];anti=[c.index(anti[j])for j in c];ed=json.load((h/'ten_nine/k6Native.json').open())['edge'];tar={sum(1<<j for j,(a,b)in enumerate(ed)if a!=k and b!=k)for k in range(6)};m=Z['m'];H3=[list(map(int,r.split()))for r in(h/'eleven_native/H3target.dat').open()];assert {sum(1<<g[j]for j in range(30)if m>>j&1)for g in H3}==tar
 S=load(False);fs=I['facets'];A=sp.Matrix([[(1 if len(f)==3 else -1)if j in f else 0 for f in fs]for j in range(30)]);H=A[[j for j in range(30)if not m>>j&1],:];assert H.shape==(10,32)
 with tempfile.TemporaryDirectory(prefix='k5_independent')as d:
  dd=Path(d)/'dd';subprocess.run(['g++','-O2',h/'gamma_extreme_rank.cpp','-o',dd],check=True);z=subprocess.run([dd],input=f'{H.rows} '+' '.join(map(str,H))+'\n',text=True,capture_output=True,check=True);n,_,_,*su=map(int,z.stdout.split());assert n==24==len(set(su));rs=[]
  for r in sorted(su):
   ii=[i for i in range(32)if r>>i&1];ko=H[:,ii].nullspace();assert len(ko)==1;L=ko[0];d0=lcm(*(int(x.q)for x in L));a=[int(x*d0)for x in L];norm=reduce(gcd,a)*(1 if a[0]>0 else -1);a=[x//norm for x in a];assert min(a)>0;row=[0]*32
   for i,q in zip(ii,a):row[i]=q
   rs.append(row)
  R=sp.Matrix(rs).T;sol=[[]for i in range(24)];C=Counter()
  for j in c:
   J=[k for k in range(24)if all(not R[i,k]for i in range(32)if S[i][j]==(0,0))];RR=R[:,J];assert RR.rank()==len(J);a,b=zip(*(S[i][j]for i in range(32)));Aa,Bb=[RR.gauss_jordan_solve(sp.Matrix(w))[0]for w in (a,b)];C[len(J)]+=1;assert RR*Aa==sp.Matrix(a)and RR*Bb==sp.Matrix(b);ws=dict(zip(J,zip(Aa,Bb)))
   for i in range(24):
    q=tuple(Fraction(x)for x in ws.get(i,(0,0)));assert sign(q)>=0;sol[i].append(q)
  assert C=={19:20,20:10} and Counter(map(tuple,V))==Counter(map(tuple,sol));s=lambda r:tuple(div(x,next(y for y in r if y!=(0,0)))for x in r);W=[s(q)for q in V];p=[W.index(s([r[j]for j in anti]))for r in V];assert len(set(p))==24
  sm=[i for i,r in enumerate(V)if sum(x!=(0,0)for x in r)==10];top=[{j for j,x in enumerate(V[i])if x!=(0,0)}for i in sm];assert len(sm)==2 and not top[0]&top[1]and p[sm[0]]==sm[1]and p[sm[1]]==sm[0];print('PASS all six allowed K5 stress graphs one native orbit, all 24 Gamma extreme rays, all 30 coefficient-face expansions uniquely fixed (19x20,20x10), fixed 24x30 matrix rank',matrix_rank(V),'explicit actual antipodal maps transport the two disjoint 10-point hinge rows and the entire complementary 20-column coefficient problems.',flush=True)
  if not deep:return
  J=sorted(set(range(30))-top[1]);Q=[[r[j]for j in J]for r in V];Q=[r for r in Q if any(x!=(0,0)for x in r)];a=json.load((t/'K5half1Meta.json').open());anchors=a['anchor'];assert all(Q[i][j]!=(0,0)for i,j in anchors)and all(Q[i][y]==(0,0)or Q[x][j]==(0,0)for(i,j),(x,y)in combinations(anchors,2));cn=Path(d)/'f.cnf';pf=Path(d)/'p';encode(Q,9,cn,anchors,True,True,False);assert hashlib.sha256(cn.read_bytes()).hexdigest()==a['sha256']
  with gzip.open(t/'K5half1.drat.gz','rb')as aa,pf.open('wb')as bb:shutil.copyfileobj(aa,bb)
  dt=Path(d)/'drat-trim';subprocess.run(['cc','-O2',h.parent/'ico_mining/external/Cadical/test/cnf/drat-trim.c','-o',dt],check=True);q=subprocess.run([dt,cn,pf],capture_output=True,text=True,check=True);assert 's VERIFIED'in q.stdout;print(q.stdout[-230:]);print('PASS width-nine impossible for BOTH 20-column half lifts. Thus any width-eleven exact K5 factor has one and only one label on each hinge row, with nine other labels. Not yet an exclusion of the full K5.',flush=True)
if __name__=='__main__':run('--fast'not in sys.argv)

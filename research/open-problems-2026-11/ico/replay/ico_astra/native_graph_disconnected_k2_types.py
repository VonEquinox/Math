"""True scalar K2 cut. Finite sign-witness phase: every nonzero residual label
contains some primitive generator of its own residual sign in every chosen
conic representation. Zero labels are genuine full physical profiles, so any
Gamma(K4) row having support at most one physical column is forbidden; in
particular all its coefficients on columns outside joint two-sign supports
are uniquely determined. Lower bounds here are literal clique witnesses:
any factor can cover at most one of a clique of conflicting positive cells."""
from k6_failure_graph_restriction import *
from original_eleven_cone_game import E
from refined_cnf import load
from residual_screen import sign,sub,mul
from sympy import Matrix
from itertools import combinations,product
from collections import Counter
from functools import lru_cache
def getray(m):
 eq=[r for j,r in enumerate(A)if not m>>j&1];n,_,_,*vv=map(int,subprocess.run(['/tmp/ico9sixpure/elevenCoords'],input=' '.join(map(str,[len(eq),*(x for r in eq for x in r)]))+'\n',text=True,capture_output=True,check=True).stdout.split());O=[vv[i*33]for i in range(n)];R=[vv[i*33+1:(i+1)*33]for i in range(n)];assert all(sum(1<<j for j,x in enumerate(r)if x)==o for r,o in zip(R,O));V=[sum(1<<j for j,b in enumerate(B)if not o&b)for o in O];return R,V
def getData():
 d=153391743;edge=json.load((h/'ten_nine/k6Native.json').open())['edge'];C={2,4};J=[i for i,e in enumerate(edge)if set(e)==C];assert J==[2,3];R,V=getray(d);sg=[sum(x*y for x,y in zip(A[J[0]],r))for r in R];assert all(a==sum(x*y for x,y in zip(A[J[1]],r))for a,r in zip(sg,R));W=[[V[i]for i,x in enumerate(sg)if x==k]for k in (1,-1)];assert all(len(v)==4 for v in W) and all(v.bit_count()>=2 for v in V)
 G,H=getray(d^sum(1<<j for j in J));live=[i for i,x in enumerate(H)if x.bit_count()>=2];G=Matrix([G[i]for i in live]).T;H=[H[i]for i in live];C0=load(False);X=[[(0,0)for j in range(30)]for i in H]
 for j in range(30):
  I=[i for i,c in enumerate(H)if c>>j&1];F=G[:,I];assert F.rank()==len(I);out0=[]
  for se in (0,1):
   v,t=F.gauss_jordan_solve(Matrix([r[j][se]for r in C0]));assert not t.rows and not any(z.q!=1 for z in v);out0.append(list(map(int,v)))
  for i,a,b in zip(I,*out0):X[i][j]=(a,b);assert sign((a,b))>=0
 return W,H,X
def solve():
 W,H,X=getData();print('4+4 true sign primitive witnesses native column masks',W,flush=True);U=(1<<30)-1;C=[(i,j)for i,x in enumerate(X)for j,y in enumerate(x)if sign(y)>0];n=len(C);lz=[sum(1<<a for a,(i,j)in enumerate(C)if j==b)for b in range(30)];g=[sum(1<<k for k,(b,c)in enumerate(C)if a!=b and j!=c and (not sign(X[a][c])or not sign(X[b][j])))for a,j in C]
 @lru_cache(None)
 def cliq(M,k):
  if k==0:return ()
  if M.bit_count()<k:return None
  if k==1:return ((M&-M).bit_length()-1,)
  while M.bit_count()>=k:
   b=M&-M;i=b.bit_length()-1;M^=b
   t=cliq(M&g[i],k-1)
   if t is not None:return (i,)+t
  return None
 def join(x):return __import__('functools').reduce(int.__or__,x,0)
 L=[[(sm,join([v[k]for k in range(4)if sm>>k&1]))for sm in range(1,16)]for v in W];passing={};cert={};ranks={};Ctot=Counter()
 for p in range(2,9):
  for q in range(2,9):
   z=11-p-q
   if not(3<=z<=6)or p*q<=p+q:continue
   cc=[];fail=[];ct=0;pf=Counter()
   for a,b in product(*L):
    if a[0].bit_count()>p or b[0].bit_count()>q:continue
    cm=U^(a[1]&b[1]);V=join([lz[j]for j in range(30)if cm>>j&1]);t=cliq(V,z+1);ct+=1;
    if t is None:cc.append((a[0],b[0],cm));pf[cm.bit_count()]+=1
    else:
     assert all(g[u]>>v&1 for u,v in combinations(t,2));cert[(z,cm)]=[C[u]for u in t];fail.append((a[0],b[0],cm))
   print('true positive/negative/zero',p,q,z,'witness subsets',ct,'exclude',len(fail),'remain',len(cc),'balanced-only columns of open cases',dict(sorted(pf.items())),flush=True);passing[f'{p}_{q}']=cc;Ctot[(p,q,z)]=[ct,len(cc)]
 (T/'discK2ScalarPhase.json').write_text(json.dumps(dict(pass0=passing,cert={f'{z}_{cm}':list(v)for (z,cm),v in cert.items()},W=W,X=X),separators=(',',':')))
 print('PASS unique primitive K4 columns (after globally dead rays), true residue candidate counts',len(cert),'distinct verified fooling witnesses',flush=True)
if __name__=='__main__':solve()

"""For physical (6,2,1), the other two groups form a 3-edge circuit.
At the 8 failures of the large axis exactly 5 actual uncalibrated
source shapes can contribute, plus one true calibrated original source.
Their residuals can be nonzero ONLY in that 3-edge set, so each live
source is in the same Gamma_D cone with demanded positive or negative
residual along the 3-cycle. Exact Gamma ray generation and colored
maximal support preserve private constraints in all continuous shapes."""
from real_rays import *
from native_graph_disconnected_k2_types import getray
from native_global_balance_joint_exact import Gp
from original_eleven_cone_game import A
from refined_cnf import load
from itertools import combinations
from collections import Counter
import subprocess,tempfile,json
Y=load(False)
globalS=tuple(tuple(r)for r in Y)
raw=tuple(sum(1<<i for i,row in enumerate(Y)if row[j]!=O)for j in range(30))
def shift(m,p):return sum(1<<p[j]for j in range(30)if m>>j&1)
def maximal(X):return sorted((a,b)for a,b in X if not any((r,s)!=(a,b)and a&r==a and b&s==b for r,s in X))
@lru_cache(None)
def prim(d):
 R,H=getray(d);use=[i for i,t in enumerate(H)if t.bit_count()>=2]
 v=next(iter([j for j in range(30)if d>>j&1]),None)
 return [(sum(1<<r for r,x in enumerate(R[i])if x),H[i],0 if v is None else (a>0)-(a<0) if(a:=sum(x*y for x,y in zip(R[i],A[v]))) else 0)for i in use]
def pack(d,D):
 j=[i for i in range(30)if D>>i&1];m=len(j)
 assert m==8
 U=[(a,z)for a in range(32)for z,b in enumerate(j)if Y[a][b]!=O]
 s0=prim(0);s=prim(d)
 F=[[],[],[]]
 for k in range(1,1<<m):
  J=sum(1<<j[l]for l in range(m)if k>>l&1)
  V=[(x,y,c)for x,y,c in s if y&J==J]
  V0=[(x,y,c)for x,y,c in s0 if y&J==J]
  def rect(V):
   A=0
   for x,y,c in V:A|=x
   B=sum(1<<p for p,b in enumerate(j)if raw[b]&A==A)
   assert B&k==k
   return A,B
  if V0:F[0].append(rect(V0))
  if any(c>0 for x,y,c in V):F[1].append(rect(V))
  if any(c<0 for x,y,c in V):F[2].append(rect(V))
 VV=[(c,a,b)for c,v in enumerate(F)for a,b in maximal(set(v))]
 rt={p:k for k,p in enumerate(sorted({(a,b)for c,a,b in VV}))}
 M=[(c,rt[a,b],tuple(k for k,(r,x)in enumerate(U)if a>>r&1 and b>>x&1))for c,a,b in VV]
 F=[[s for s,(a,b)in enumerate(U)if sign(sub(mul(Y[i][j[z]],Y[a][j[b]]),mul(Y[i][j[b]],Y[a][j[z]])))>0]for i,z in U]
 return U,M,F,VV

def main(arg):
 mode=arg[1] if len(arg)>1 else 'coplanar'
 assert mode in ['coplanar','noncoplanar']
 Q=set(map(tuple,json.loads((P/f't10_triangle_{mode}8_candidates.json').read_text())))
 left=Q.copy();res=[];ct=Counter()
 with tempfile.TemporaryDirectory(prefix='ico_tricol_')as t:
  f=Path(t)/'go';subprocess.run(['g++','-O3','-march=native',P/'t10_colored_receiver.cpp','-o',f],check=True)
  while left:
   d,D=min(left);o={(shift(d,p),shift(D,p))for p,r in Gp};assert o<=left;left-=o
   V,M,R,rr=pack(d,D);r=[]
   for p0 in [2,3]:
    U=[len(res),len(V),len(M),1,p0]
    for c,x,v in M:U.extend([c,x,len(v),*v])
    for v in R:U.extend([len(v),*v])
    pp=list(map(int,subprocess.run([f],input=' '.join(map(str,U))+'\n',capture_output=True,text=True,check=True).stdout.split()))
    assert len(pp)>=9;r.append(pp)
   ct['real physical orbit cases']+=len(o);ct['remaining physical masks']+=len(o)*bool(any(p[7] or p[8] for p in r))
   res.append((d,D,len(o),r));print('real signed residual triangle→equator',d,D,'orbit',len(o),'color options',r,flush=True)
 print('all exact colored candidates',len(res),dict(ct),flush=True)
 (P/f't10_triangle_{mode}8_colored.json').write_text(json.dumps(res,separators=(',',':'))+'\n')
if __name__=='__main__':main(sys.argv)

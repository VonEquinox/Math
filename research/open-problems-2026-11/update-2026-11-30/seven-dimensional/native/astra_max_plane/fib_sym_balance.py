"""Exact higher differences of the centered odd basis, plus rational nearest coefficients and native layer verification."""
from math import comb
from fractions import Fraction as F
import itertools,sys,json,random
from pathlib import Path
from fib_sym_construct import lift
from fib_sym_safety import audit
R=Path(__file__).parent/'certificate_examples'
def init(N):
 K,v,C,co=lift(N);m=N-2
 # coefficients in physical variables (merging formal constant, S0, S1 into the pure edge orbit)
 cc=[[2*x[0]+(m*x[1]if len(x)>1 else 0)]+x[2:]+[0]*(m+1-len(x)) for x in C]
 H=[F(K,N*(m+1)*comb(m,i)) for i in range(m+1)];h=[2*H[0]+m*H[1]]+H[2:] if m else [2*H[0]]
 # Restore ideal coefficients in the centered odd basis relative to returned integer representative; independent leading degrees after r0/r1 merged except d=1, whose output is zero.
 A=[j for j,B in enumerate(cc)if any(B)];C=[cc[j] for j in A];q=[t-y for t,y in zip(h,v)];la=[]
 for B in C:
  j=max(i for i,b in enumerate(B)if b);z=q[j]/B[j];la.append(z)
  for i,b in enumerate(B):q[i]-=z*b
 assert not any(q)
 return K,v,C,la,h
def out(N,K,v,tag):
 m=N-2;tgt=[K//((t+1)*(m+1-t))for t in range(m+1)]
 assert min(v)>=0 and all(v[0]+sum(w*((comb(t,j)if j<=t else 0)+(comb(m-t,j)if j<=m-t else 0))for j,w in enumerate(v[1:],2))==y for t,y in enumerate(tgt))
 path=R/('fib_sym_first_N%03d.json'%N);path.write_text(json.dumps(dict(N=N,K=K,source=tag,pair_and_star=v),separators=(',',':'))+'\n');return True
def sig(N,seed=123):
 K,v,C,l,h=init(N)
 if min(v)>=0:return out(N,K,v,'nearest')
 n=len(C);H=len(v);rng=random.Random(seed)
 orders=[list(range(n)),list(reversed(range(n))),*[[*range(j,n,2),*range(1-j,n,2)]for j in [0,1]]]
 for D in range(1,9):
  for order in orders:
   scaled=[l[j]for j in order]
   for _ in range(D):
    for j in range(1,n):scaled[j]+=scaled[j-1]
   for j0 in [F(1,2),F(1,4),F(3,4),F(0),F(1,8),F(7,8)]:
    Z=[(x+j0).__floor__() for x in scaled]
    for _ in range(D):
     for j in range(n-1,0,-1):Z[j]-=Z[j-1]
    w=[a+sum(e*C[t][i]for e,t in zip(Z,order))for i,a in enumerate(v)]
    if min(w)>=0:return out(N,K,w,'centered_differences_%s'%D)
 return False
if __name__=='__main__':
 bad=audit(620)
 for N in (map(int,sys.argv[1:]) if len(sys.argv)>1 else bad):
  if N<4:continue
  worked=sig(N);print('balance',N,worked,flush=True)

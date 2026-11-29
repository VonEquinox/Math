"""Necessary native contact rules on a single genuine direction line when rank(V)=7: right-profile heights normalized, every fixed target assigned to an opposed pair. Every simple bipartite cycle requires a STRICT positive dependence, with alternating signs. Full 10-fixed-face oriented circuits reconstructed exactly. No temporal/solver negatives are used."""
from native_graph_k5_calibration_families import *
from native_graph_k5_rank4_local import null
from residual_screen import O,sign,matrix_rank
from itertools import product,combinations
x=t/'cal2';x.mkdir(exist_ok=True);F0=[S[i]for i in fixed];A=[];cirs=[]
for k in(2,3,4,5):
 for I in combinations(range(10),k):
  u=null(list(zip(*(F0[i]for i in I))))
  if len(u)!=1 or any(q==O for q in u[0]):continue
  p=sum(1<<i for i,a in zip(I,u[0])if sign(a)>0);n=sum(1<<i for i,a in zip(I,u[0])if sign(a)<0);assert p and n;cirs.extend([(p,n),(n,p)])
def allowed(a,b):
 M=0
 for p,n in cirs:
  if not(p&~a or n&~b):M|=p|n
 return M==a|b
with (x/'signedFixedCycles.dat').open('w')as fp:
 for k in(2,3):
  for u in combinations(range(10),k):
   a=sum(1<<j for j in u)
   for v in combinations([j for j in range(10)if not a>>j&1],k):
    b=sum(1<<j for j in v)
    if allowed(a,b):print(a,b,file=fp)
print('precise native signed minimal circuits',len(cirs)//2,'support positive coverage yields all strict six and four cycles')

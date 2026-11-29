"""Canonical nonnegative quotient of a ray coefficient lift. Keep the positive linear statistics of per-factor Γ-coordinates that are uniquely determined on each of the thirty physical columns; they remain valid for every width hypothesis. Here exhibit all one-, two- or three-coordinate tied statistics and their complete rank. Different from adding arbitrary inequalities valid only on the target polytope."""
from native_graph_partition_atlas import *
from native_graph_ray_lift import build
from itertools import combinations
from functools import reduce
from math import gcd,lcm
from fractions import Fraction as F
from residual_screen import matrix_rank,sign
from refined_cnf import encode,load,best_fooling
def calc(m,limit=3):
 R,P,Q,N,_,_=build(m);n=R.cols;vv=Matrix(N)if N else Matrix(0,n,[]);rank=vv.rank();H=[tuple(vv[:,i])for i in range(n)];st=[]
 for k in range(1,limit+1):
  for s in combinations(range(n),k):
   if not all(sum(z)==0 for z in zip(*(H[i]for i in s))):continue
   if any(t<s1 for t in st for s1 in [frozenset(s)]):continue
   st.append(frozenset(s))
 z=[];used=set();g=lambda i:tuple(tuple(int(a)for a in q)for q in i)
 for s in st:
  row=[(sum(P[j][i]for i in s),sum(Q[j][i]for i in s))for j in range(30)]
  d=lcm(*(int(F(v).denominator)for t in row for v in t));r=[(int(a*d),int(b*d))for a,b in row];g0=reduce(gcd,(v for t in r for v in t),0);assert g0 and all(sign(t)>=0 for t in r);r=[tuple(x//g0 for x in t)for t in r];t=tuple(r)
  if t not in used:used.add(t);z.append((sorted(s),r))
 W=[[sum(k in s for s0 in [1])for k in range(n)]for s in st];print('Identifiable quotient mask',m,'rays,ray rank, rank of all local ambiguities',n,R.rank(),rank,'global identifiable covector dim',n-rank,'of which zero-one indecomposable short sums',len(st),'independent',Matrix(W).rank(),'distinct target rows',len(z),'target rank',matrix_rank([r for s,r in z]),flush=True);(T/f'id{m}.json').write_text(json.dumps({'m':m,'short':z},separators=(',',':')));return z
if __name__=='__main__':calc(int(sys.argv[1]),int(sys.argv[2])if len(sys.argv)>2 else 3)

"""Trade a square positive orbit basis's huge rational denominators for a finite decimal core and literal one-axis repair.
The result is verified exactly by row profiles, not by optimizer or floating point."""
from pathlib import Path
from fractions import Fraction as F
from math import comb
from collections import Counter
from sympy import Matrix
import json,sys
P=Path(__file__).parent/'certificate_examples'
def shape_counts(N,q):
 q=[i for i in q if i>=2];p=2+sum(q)-len(q);z=N-2-sum(q);d={(0,0):1};m=N//2
 for a in q:
  old=d;d=old.copy()
  for (h,j),v in old.items():
   if a+h<m:d[h+a,j+1]=d.get((h+a,j+1),0)+v
 return [sum(s*comb(p,1+h-j)*comb(z,t-1-h)for(h,j),s in d.items()if 0<=1+h-j<=p and 0<=t-1-h<=z)for t in range(1,m+1)]
def compact(src):
 J=json.loads(Path(src).read_text());N=J['N'];m=N//2;q=[tuple(b)for b,v in J['weights']];x=[F(v)for b,v in J['weights']];A=[shape_counts(N,b)for b in q];D=[comb(N,t)for t in range(1,m+1)];a1=Matrix([N]+[0]*(m-1));V=Matrix(A).T;v=V.inv()*a1;v=[F(int(a.p),int(a.q))for a in v];lo=min([x0/di for x0,di in zip(x,v)if di>0]+[1]);delta=lo/2
 z=[a-delta*b for a,b in zip(x,v)];assert min(z)>0
 for pow10 in range(2,2000):
  L=10**pow10;c=[(a*L).__floor__()for a in z];e=[1-F(sum(s*a[j]for s,a in zip(c,A)),L*D[j])for j in range(m)];assert min(e)>=0
  G={q0:F(ci,L)for q0,ci in zip(q,c)if ci};badj=lambda t: (N-3,1) if t==2 else tuple(sorted((t-1,N-t-1),reverse=True))
  u=e[0]
  for t in range(2,m+1):
   b=badj(t);vv=shape_counts(N,b);assert all(not n for i,n in enumerate(vv[1:],2)if i!=t)and vv[t-1]>0
   mass=e[t-1]*D[t-1]/vv[t-1];G[b]=G.get(b,F())+mass;u-=mass*F(vv[0],N)
  if u<0:continue
  b=(N-2,);G[b]=G.get(b,F())+u*N/(N-1);G={b:w for b,w in G.items()if w};break
 else:raise AssertionError('decimal budget')
 assert sum(G.values())==sum(F(1,j)for j in range(1,N))
 rows=[shape_counts(N,b)for b in G]
 assert all(sum(v*a[j]for v,a in zip(G.values(),rows))==D[j]for j in range(m))
 C=dict(N=N,smin=min(N-b.count(1)for b in G),mode='yes',weights=[(list(b),str(w))for b,w in G.items()]);f=P/f'sparseShort_N{N}_s{C["smin"]}.json';f.write_text(json.dumps(C,separators=(',',':'))+'\n');print('compact',N,'delta',float(delta),'decimals',pow10,'types',len(G),'file bytes',f.stat().st_size,'support',C['smin'],flush=True)
if __name__=='__main__':compact(sys.argv[1])

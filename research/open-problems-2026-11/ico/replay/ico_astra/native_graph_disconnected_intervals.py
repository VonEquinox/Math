"""All basic feasible representations of the THIRTY genuine S columns in
a true cut-constrained shape cone. Mark union-of-minimal supports; never
choose a particular global decomposition or presume common coordinates.
After eliminating per-column equality coordinates, facets are c_i>=0 in a
1--6 dimensional affine subspace. A vertex has as many independent zero
coordinates as degrees of freedom. Exact minors are checked in Z[phi]."""
from native_graph_ray_lift import build
from fractions import Fraction as F
from math import lcm
from pathlib import Path
import subprocess,json,sys
p=Path(__file__).resolve().parent;t=p/'nativeGraph';m=int(sys.argv[1]);R,P,Q,N,jj,info=build(m);n=R.cols;sa=[];at=0
with(t/f'disconnectedValue{m}.dat').open('w')as f:
 print(30,n,file=f)
 for j,(sz,dim)in enumerate(info):
  cols=[i for i in range(n)if P[j][i]or Q[j][i]or any(N[k][i] for k in range(at,at+dim))];print(j,len(cols),dim,file=f)
  for i in cols:
   A=list(map(F,[P[j][i],Q[j][i]]+[N[k][i] for k in range(at,at+dim)]));h=lcm(*[a.denominator for a in A]);print(i,h,*(int(a*h)for a in A),file=f)
  at+=dim
assert at==len(N)
assert subprocess.run(['/tmp/ico9sixpure/disconnectedValues',t/f'disconnectedValue{m}.dat',t/f'disconnectedValue{m}.fib']).returncode==0

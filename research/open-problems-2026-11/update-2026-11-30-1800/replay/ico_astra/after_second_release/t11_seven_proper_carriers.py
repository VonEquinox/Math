"""Exact physical planes, all affine-valid pure 7+4 mask pairs, and mandatory
joint nonnegative support closure in every listed proper slice chart."""
from replay_common import *
import subprocess,tempfile,json
Q=json.loads((FROZEN/'t11_q7_small4_sparse_gauge_candidates.json').read_text())
T=json.loads((P/'t11_seven_source_charts.json').read_text())
R=[mask(i for i,a in enumerate(z)if a!=O)for z in S]
A0=[(mask(i for i,z in enumerate(a)if z>0),mask(i for i,z in enumerate(a)if z<0))for a in A]
def planes():
 for a,b,c in combinations(range(30),3):
  q=ker([V[a],V[b],V[c]]);assert len(q)==1
  Z=[0]*3
  for i,v in enumerate(V):Z[sign(dot(q[0],v))+1]|=1<<i
  yield(a,b,c,Z[2],Z[0],Z[1])
with tempfile.TemporaryDirectory(prefix='ico_7_proper_')as d:
 exe=Path(d)/'go';subprocess.run(['g++','-std=c++17','-O3','-march=native',P/'t11_seven_proper_carriers.cpp','-o',exe],check=True)
 with (P/'t11_seven_proper_carriers_candidates.dat').open('w')as out:
  D='\n'.join(' '.join(map(str,x))for x in [*((r,*l)for r,l in zip(R,A0)),*planes(),[len(T)],*((m,n,*F)for m,n,F,c,h in T),[len(Q)],*Q])+'\n'
  subprocess.run([exe],input=D,text=True,stdout=out,check=True)

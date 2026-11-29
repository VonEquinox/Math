"""Self-contained exact primal + geometric dual replay. Reuses only the bundled geometry source in sibling early_pair_threshold, or a user-supplied original 1052-line maximal-real output."""
from pathlib import Path
from fractions import Fraction as F
from itertools import permutations
from tempfile import TemporaryDirectory
import subprocess,sys,json
p=Path(__file__).resolve().parent;q=json.loads((p/'certificate.json').read_text());G=[x+y for x in permutations(range(2))for y in permutations(range(2,7))];assert len(G)==240
Q=[(F(29,12),F(1,30)),(F(25,12),F(1,5)),(F(40,21),F(2,7)),(F(0),F(1))]
for t,w in [(F(0),F(29,12)),(F(2),F(149,60)),(F(25,12),F(5,2)),(F(8,3),F(8,3))]:
 src=q['points'][str(t)];h=[F(0)for i in range(64)];mass=F(0);assert max(a+t*b for a,b in Q)==w
 for d,c,x in src['primal']:
  x=F(x);assert d>0 and len(c)==7 and sum(c)==2*d and x>0;mass+=x
  coeff=[tuple(c[g[i]]for i in range(7))for g in G];
  for s in range(64):
   v=sum(sum(r[i]for i in range(6)if s>>i&1)==d for r in coeff);h[s]+=F(x*v,240)
 assert mass==F(src['value'])==w and h[0]==0 and h[3]==t and min(h[i]for i in range(1,64)if i!=3)>=1
 print('raw S2xS5 native orbit mixture',t,'mass',w,'q hits',h[3],'normal min/max',min(h[i]for i in range(1,64)if i!=3),max(h[i]for i in range(1,64)if i!=3),'orbit rows',len(src['primal']))
with TemporaryDirectory()as tmp:
 t=Path(tmp);geo=t/'geom'
 if len(sys.argv)>1:tab=Path(sys.argv[1]).absolute()
 else:
  ds=p.parent/'early_pair_threshold/geometry/maximal_real.cpp';subprocess.run(['g++','-O3','-std=c++17',ds,'-o',geo],check=True);tab=t/'max.tsv'
  with tab.open('w')as f:subprocess.run([geo,'6'],check=True,stdout=f)
 subprocess.run(['g++','-O3','-std=c++17',p/'direct_duals.cpp','-o',t/'check'],check=True);subprocess.run([t/'check',tab],check=True)
print('PASS true four-piece fractional price for every real t>=0 by endpoint interpolation, then add t-8/3 units of x1=1. Integer optimum is a different question.')

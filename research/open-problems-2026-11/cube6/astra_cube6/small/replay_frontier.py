"""From first principles: classify all real maximal planes by bounded Cramer
determinants, then verify the entire fractional six-cube nonunit frontier. No
numerical optimization, NumPy or SciPy is used. Python 3/C++17 only."""
import sys,tempfile,subprocess,json,os
from pathlib import Path
from fractions import Fraction as F
import capacity_frontier as v
p=Path(__file__).resolve().parent
with tempfile.TemporaryDirectory(prefix='cube6-frontier-') as d:
 t=Path(d);subprocess.run([os.environ.get('CXX','c++'),'-std=c++17','-O3',p/'enumerate_maximal.cpp','-o',t/'gen'],check=True)
 q=subprocess.run([t/'gen','6'],capture_output=True,text=True,check=True);assert 'traces=223559' in q.stderr
 C={}
 for ln in q.stdout.splitlines():
  den,*a,mask=map(int,ln.split());co=tuple(sorted(a+[2*den-sum(a)]));cs=[]
  for r in v.V:
   if sum(co[i] for i in range(7) if r>>i&1)==den:cs.append(r.bit_count())
  sig=tuple(cs.count(j) for j in (1,2,3));w=sum(b*c for b,c in zip(sig,(10,2,1)));assert w<=60
  C[den,co]=(sig,w!=60);v.T[sig]=int(w!=60)
 assert len(C)==243 and len(v.T)==131
 v.verify(json.loads((p/'frontier6.json').read_text()))

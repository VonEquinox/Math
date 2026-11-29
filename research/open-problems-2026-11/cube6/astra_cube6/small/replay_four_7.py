"""Rebuild all spatially maximal real 4D planes and two independent finite enumerations."""
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess,itertools
p=Path(__file__).resolve().parent
with TemporaryDirectory(prefix='cube4-7-replay-') as w:
 w=Path(w)
 for name in ('enumerate_maximal','four_optimal','four_independent','four_raw'):
  subprocess.run(['c++','-O3','-std=c++17',str(p/(name+'.cpp')),'-o',str(w/name)],check=True)
 sub=subprocess.run([str(w/'enumerate_maximal'),'4'],text=True,capture_output=True,check=True);assert 'traces=95' in sub.stderr
 V=[1<<i for i in range(5)]+[(1<<i)|(1<<j) for i,j in itertools.combinations(range(5),2)];S=set()
 for line in sub.stdout.splitlines():
  d,*a,h=map(int,line.split());a=a+[2*d-sum(a)]
  for b in set(itertools.permutations(a)):
   S.add(sum(1<<j for j,x in enumerate(V) if sum(b[i] for i in range(5) if x>>i&1)==d))
 assert len(S)==95;(w/'geometry').write_text('\n'.join(map(str,sorted(S)))+'\n')
 subprocess.run([str(w/'four_optimal'),str(w/'patterns')],check=True);subprocess.run([str(w/'four_independent'),str(w/'patterns'),str(w/'geometry')],check=True)

 subprocess.run([__import__("sys").executable,str(p/"all_realisable_four.py"),str(w/"raw")],check=True)
 subprocess.run([str(w/"four_raw"),str(w/"raw"),str(w/"patterns"),str(w/"actual")],check=True)
 subprocess.run([__import__("sys").executable,str(p/"verify_four_tight.py"),str(w/"actual")],check=True)

"""Check the two-positive cases and both kinds of one-positive family; the single h=2 free pair cannot coexist with any positive singleton excess."""
from pathlib import Path
import sys,subprocess
p=Path(__file__).resolve().parent
for a,b in((1,1),(1,2),(1,4),(4,4),(4,8)):
 for mode in('first','ind'):
  stem=p/'twoplus_actual'/f'{mode}-{a}-{b}';upper=Path(str(stem)+'.log').read_text().splitlines()[-1];low=Path(str(stem)+'-low.log').read_text().strip();assert upper.startswith('B 0 C 1 ')and upper.endswith('surviving upper systems 0')and low==('TOTAL 0 0 0 0 0 0'if mode=='first'else'INDEPENDENT 0 nodes 0 quartic-completions 0 parity-survivors 0')
print('5/5 two-positive singleton orbits proved impossible by two native methods.',flush=True)
for k in('h2double','h2single'):subprocess.run([sys.executable,'-B',str(p/'audit_projected_families.py'),k,*sys.argv[1:]],check=True)
print('PASS: h=2 exact 11 at every one of the seven singleton cuts, with a fixed necessary crossing cut.')

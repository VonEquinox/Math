from pathlib import Path
import subprocess,sys
p=Path(__file__).resolve().parent;subprocess.run([sys.executable,'-B','verify_one3.py'],cwd=p,check=True)
for v,hh in [(3,[4,58,0,0,0]),(7,[0,1,0,0])]:
 for b,n in enumerate(hh):
  for pre in ['non','ind']:
   hi=(p/f'{pre}-{v}-{b}.log').read_text().splitlines()[-1];assert int(hi.split()[-1])==n and 'surviving upper systems' in hi
   lo=(p/f'{pre}-{v}-{b}-low.log').read_text().splitlines()[-1].split();assert int(lo[1])==n
   if pre=='non':assert list(map(int,lo[3:]))==[0,0,0,0]
   else:assert lo[-4:]==['quartic-completions','0','parity-survivors','0']
print('PASS unique triple deficiency iff singleton: positive on an entire seven-point orbit and complete double spectral exclusions on the two other orbits (21+35 points).')

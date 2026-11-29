from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess,sys
p=Path(__file__).resolve().parent
with TemporaryDirectory() as z:
 d=Path(z);subprocess.run([sys.executable,'-B',p/'prepare.py',d],check=True)
 for f in('h1','h23'):subprocess.run(['g++','-std=c++17','-O3',p/(f+'.cpp'),'-o',d/f],check=True)
 subprocess.run([d/'h1',p/'dual-invariants.dat','10','123',d/'h1expanded.dat'],check=True)
 for h,expected in[(3,0),(2,62468)]:
  rr=subprocess.run([d/'h23',str(h),'26',p/'dual-invariants.dat',d/'rows.dat',d/f'h{h}.dat'],stdout=subprocess.DEVNULL,stderr=subprocess.PIPE,text=True,check=True);print(rr.stderr,end='')
  assert f'ALL {h} 26 total signed with any coating {expected}' in rr.stderr
print('PASS all h>=1 except h=2 fail necessary arithmetic. The h=2 matches may have negative row multiplicities: NOT a physical 63-plane construction.')

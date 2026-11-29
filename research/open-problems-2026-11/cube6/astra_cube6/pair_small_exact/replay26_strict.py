"""Cold source-to-result replay for G0(26)=64. Does not read frozen instances, branch logs, binary or sign-lattice inputs."""
from pathlib import Path
from tempfile import TemporaryDirectory
from shutil import copy2,copytree
import subprocess,sys
p=Path(__file__).resolve().parent
def run(*a):subprocess.run([str(v)for v in a],check=True)
with TemporaryDirectory() as top:
 t=Path(top);d=t/'pair_small_exact';d.mkdir();copytree(p/'src',d/'src');copytree(p/'include',d/'include');(d/'bin').mkdir()
 for f in('high','low','alt_high'):run('g++','-std=c++17','-O3',d/'src'/(f+'.cpp'),'-o',d/'bin'/f)
 for f in('reduce.py','alt26_strict.py','audit26_strict.py'):copy2(p/f,d/f)
 r=(p/'run.py').read_text();old='if phase!=-1 and i%3!=phase:continue';assert r.count(old)==1;(d/'run.py').write_text(r.replace(old,'if h!=0:continue\n '+old))
 q=t/'robust11/three_patterns/positive_real_spectrum';q.mkdir(parents=True);copy2(p.parent/'robust11/three_patterns/positive_real_spectrum/strict-k26-m64.json',q)
 run(sys.executable,'-B',d/'reduce.py','26','63');run(sys.executable,'-B',d/'run.py','26','63');run(sys.executable,'-B',d/'audit26_strict.py');run(sys.executable,'-B',d/'alt26_strict.py','26','63')
 print('PASS cold replay: new exact height-zero frames and low solver, direct native upper and independent high order.')

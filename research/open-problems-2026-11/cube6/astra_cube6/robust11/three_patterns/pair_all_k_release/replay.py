"""Quick = check all raw witnesses, positive periods, and saved file integrity. --full additionally recompiles every exceptional lower from source into a fresh temporary tree; no old .done files/data geometry are consulted."""
from pathlib import Path
from tempfile import TemporaryDirectory
from shutil import copytree
from hashlib import sha256
import sys,subprocess
p=Path(__file__).resolve().parent
def run(*v):subprocess.run([str(x)for x in v],check=True)
def py(*a):run(sys.executable,'-B',*a)
for l in(p/'SHA256SUMS').read_text().splitlines():
 h,n=l.split(maxsplit=1);assert sha256((p/n).read_bytes()).hexdigest()==h,n
py(p/'verify_witnesses.py');py(p/'early_pair_threshold/residue/verify_pair_small_remainders.py')
if '--full'in sys.argv:
 py(p/'elementary/triple_tight_geometry.py')
 py(p/'small_pair_table'/('replay_small.py' if '--rowwise' in sys.argv else 'batch_small.py'))
 py(p/'early_pair_threshold/replay_final.py','--full')
 py(p/'strict16_release/replay.py')
 with TemporaryDirectory()as tmp:
  t=Path(tmp)/'g11';copytree(p/'free_pair_release',t);py(t/'reproduce.py','--jobs','2')
 print('PASS exact lower exceptions at grades 4,9,11,14,16,26 and threefold tight-set classification. See README for analytic remainder lower bounds and elementary grades 1,2.')
print('PASS: six-dimensional two-label puncture classification.')

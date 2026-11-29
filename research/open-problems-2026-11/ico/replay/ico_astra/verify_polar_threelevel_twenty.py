"""One command: regenerate the independent continuum envelope, then exactly verify the two DRATs for native 30×20 matrices over the entire survivor domain. No slope sample is used to generalize a result."""
from pathlib import Path
import subprocess,sys
H=Path(__file__).resolve().parent
subprocess.run([sys.executable,H/'verify_polar_threelevel_pencils.py'],cwd=H,check=True)
from polar_three_level20_cnf import main
for domain in ('point0','all'):main(domain,0,True)
print('PASS true six-dimensional polar, residual rank two: if its balanced four-section has a real three-level coefficient slope it has at least twenty-one vertices. This is NOT unconditional exclusion of width eleven.',flush=True)

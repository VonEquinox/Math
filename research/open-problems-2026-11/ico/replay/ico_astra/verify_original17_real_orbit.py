from pathlib import Path
import sys,os,subprocess
h=Path(__file__).resolve().parent
for cmd in [['original17_restrict_highfaces.py'],['original17_highface_matching.py'],['original17_highface_finish.py'],['verify_original17_xc12.py']+(['--deep']if '--deep'in sys.argv else[])]:
 subprocess.run([sys.executable,*cmd],cwd=h,check=True)
print('PASS unrestricted real height parameter entire literal 15-position four-defect orbit at width17 excluded inside any six-dimensional 11-vertex outer. Other failure supports and wider sections not settled.',flush=True)

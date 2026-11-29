"""Fully labelled native contact orbits; different root directions and re-evaluation of the actual rational certificates. --deep includes the earlier physical one-/two-/three-/four-defect and six-role chart transfers."""
from pathlib import Path
import subprocess,sys
h=Path(__file__).resolve().parent
def run(*a):subprocess.run([sys.executable,*a],cwd=h,check=True)
if '--deep'in sys.argv:
 run('verify_ten_seven_universal.py','--deep');run('verify_nine_four_rank2.py');run('verify_nine_overlap_roles.py','--integer');run('verify_nine_k24_overlap.py')
run('verify_nine_true_three_real.py');run('verify_nine_true_three_real.py','--orphan');run('verify_nine_double_pencils.py');run('verify_nine_three_corner.py');run('verify_nine_opposite.py')
print('PASS the nine-direction real original six-dimensional eleven-source shore requires >=6 collinear projective triples. Unrestricted width eleven is not excluded.')

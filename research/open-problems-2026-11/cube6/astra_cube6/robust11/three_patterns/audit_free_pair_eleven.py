"""Portable final audit of all h; validates actual pre-existing original ledgers rather than renewing all long-running searches."""
from pathlib import Path
from subprocess import run
import sys
p=Path(__file__).resolve().parent
for args in [('verify_pair_zero.py',),('audit_cut_one.py','--complete'),('audit_punctured_pair.py','first','5'),('audit_actual_nonunit.py','5','4','3','2'),('audit_pair_singleton_rigidity.py',),('audit_pair_onecross_all.py',),('audit_h5_slot_all.py',),('audit_pair_with_guard.py','2'),('audit_pair_with_guard.py','3'),('audit_pair_with_guard.py','4'),('verify_actual28.py',)]:
 print('check',*args,flush=True);run([sys.executable,'-B',str(p/args[0]),*args[1:]],cwd=p,check=True)
print('PASS free pair puncture exact 28: actual h=0,1,2,3,4,5,6,7,8, and h>=9 via separately certified total deficit at least three. The 28-plane explicit construction using five cyclic families is checked on all 64 original vertices.')

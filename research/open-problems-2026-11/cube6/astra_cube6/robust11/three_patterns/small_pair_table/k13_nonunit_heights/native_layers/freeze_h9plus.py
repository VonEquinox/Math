from pathlib import Path
from datetime import datetime,timezone
import subprocess,sys
p=Path(__file__).resolve().parent;print('freeze UTC',datetime.now(timezone.utc),flush=True)
for args in [('verify_full_h9.py',),('ledger_ext.py','8')]:subprocess.run([sys.executable,'-B',p/args[0],*args[1:]],check=True)
for n in ['h8-splus-full-control.log','three-actual-geometry-fixed.log','three-actual-refill.log']:
 print(n,(p/n).read_text(),end='')
print('highest proven physical hole 5; kept out-of-sample attacks h6..8 separate.')

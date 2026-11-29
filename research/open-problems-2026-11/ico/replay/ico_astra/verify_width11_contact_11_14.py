from pathlib import Path
import subprocess,sys
from verify_original_width11_nested import main
h=Path(__file__).resolve().parent
def go():
 main();f=h/'original19_many_native/physical_total.log';assert 'all four actual 19-source height bodies'in f.read_text()
 for i,steps in enumerate((6623855,2604219,1952966,6479055)):
  s=(h/f'original19_eight_nested_{i}.log').read_text();assert 's VERIFIED'in s and str(steps)+' resolution steps'in s
  if '--repeat-19'in sys.argv:subprocess.run([sys.executable,h/'original19_eight_native_nested.py',str(i),'--replay'],check=True)
 print('PASS all original-height-only source models: true width11 contact upper for s=11/12/13/14 now 21/23/24/25, versus unconstrained exact 22/24/26/26. No width11 witness.',flush=True)
if __name__=='__main__':go()

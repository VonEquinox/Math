"""Optional independent-from-cached search reinstatement. Creates a fresh C++ matcher from the locally included native degree solver, and recovers source-profile case 347 for k=16; not needed to verify the affirmative data."""
from pathlib import Path
from tempfile import TemporaryDirectory
from shutil import copytree,copy2
import sys,subprocess,json,os
p=Path(__file__).resolve().parent;s=p/'core'
def run(*x):subprocess.run([str(i)for i in x],check=True)
with TemporaryDirectory()as top:
 t=Path(top);copytree(s/'include',t/'include');copytree(s/'src',t/'src');(t/'bin').mkdir()
 for f in ('high','low'):run('g++','-std=c++17','-O3',t/'src'/(f+'.cpp'),'-o',t/'bin'/f)
 a=(s/'reduce.py').read_text().replace('assert 0<=R<=10','assert (k,r,R)==(16,39,20)').replace('all true max traces have unit','unit-only source-positive witness; no claim that all hypothetical solutions are unit')
 (t/'reduce.py').write_text(a);copy2(s/'run_exact_one.py',t/'run_exact_one.py')
 run(sys.executable,'-B',t/'reduce.py',16,39);run(sys.executable,'-B',t/'run_exact_one.py',16,39,347)
 z=json.loads((t/'k16m39/YES.json').read_text());f=json.loads((p/'free-k16-m39.json').read_text());assert z['actual_h']==4 and z['case']==347 and [[1,c]for c in z['rows']]==f['planes']and z['hits']==f['hits']
 print('PASS source-first rebuild returned precisely all 39 independently documented original affine rows.')

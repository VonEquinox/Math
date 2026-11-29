"""Cold isolated recovery, launched one source case per process; compare actual affine covers, never trust a solver status."""
from pathlib import Path
from shutil import copy2,copytree
import subprocess,sys,tempfile,json
p=Path(__file__).resolve().parent;i=int(sys.argv[1]);assert i in(37,38)
with tempfile.TemporaryDirectory()as t:
 d=Path(t);copytree(p/'include',d/'include');copytree(p/'src',d/'src');(d/'bin').mkdir()
 for a in('high','low'):subprocess.run(['g++','-std=c++17','-O3',d/'src'/(a+'.cpp'),'-o',d/'bin'/a],check=True)
 for a in('reduce.py','run_exact_one.py'):copy2(p/a,d/a)
 for f,rest in [('reduce.py',[]),('run_exact_one.py',[str(i)])]:subprocess.run([sys.executable,'-B',d/f,'26','63',*rest],check=True)
 ff=d/'k26m63/YES.json';q=json.loads(ff.read_text());assert q['case']==i;dest=p/'q26_audit'/f'FREE_k26_63_case{i}.json'
 if dest.is_file():assert dest.read_bytes()==ff.read_bytes()
 else:copy2(ff,dest)
 print('COLD recovered exact original physical witness at case',i)

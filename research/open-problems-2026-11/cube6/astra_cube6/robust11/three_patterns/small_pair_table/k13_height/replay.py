from pathlib import Path
from tempfile import TemporaryDirectory
from shutil import copytree,copy2
import subprocess,sys,os
p=Path(__file__).resolve().parent;src=p.parent/'strict_search';F=p.parent.parent/'early_pair_threshold'
def run(*a,**kw):return subprocess.run([str(x)for x in a],check=True,**kw)
with TemporaryDirectory()as tmp:
 t=Path(tmp);w=t/'job';w.mkdir();copy2(p/'reduce.py',w);copy2(p/'audit.py',w);B=t/'bin';B.mkdir();copytree(src/'include',B/'include');copytree(src/'src',B/'src')
 for name in('high','low'):run('g++','-O3','-std=c++17',B/'src'/f'{name}.cpp','-o',B/name)
 s=(p/'run.py').read_text().replace("'/tmp/euler-stricthigh-all'",repr(str(B/'high'))).replace("'/tmp/euler-strictlow-all'",repr(str(B/'low'))).replace("FN=p.parents[1]/'positive_real_spectrum/free-k13-m32.json'","FN=p/'unexpected-solution.json'").replace("timeout=float(sys.argv[2])*5","timeout=None").replace("timeout=float(sys.argv[2])","timeout=None")
 (w/'run.py').write_text(s);run(sys.executable,'-B',w/'run.py',t/'logs',0);run(sys.executable,'-B',w/'audit.py',t/'logs')
print('PASS freshly generated all 94 h=12 cases; graph tables were not read.')

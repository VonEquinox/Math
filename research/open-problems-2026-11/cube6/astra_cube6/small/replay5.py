"""Fresh replay: all eleven finite positive witnesses, Walsh lower tests for k=10,14,
unrestricted exhaustive lower test for k=5. No floating-point solver result is trusted."""
from pathlib import Path
import json,os,sys,subprocess,tempfile
from collections import Counter
p=Path(__file__).resolve().parent
expected=[10,13,14,17,19,21,24,26,28,30,33]
def run(*cmd,env=None):
 t=subprocess.run([str(x) for x in cmd],text=True,capture_output=True,check=True,env=env);return t.stdout,t.stderr
for k0,cover in json.loads((p/'five-small-witnesses.json').read_text()).items():
 k=int(k0);h=expected[k-4]
 out=[sum(z for d,v,z in cover if sum(a for j,a in enumerate(v) if s>>j&1)==d) for s in range(32)]
 assert all(len(v)==5 and d>0 and z>0 for d,v,z in cover)
 assert out[0]==0 and min(out[1:])>=k and sum(z for d,v,z in cover)==h
 print(k,h,dict(sorted(Counter(out[1:]).items())))
for k,h,orbits in [(10,23,42),(14,32,1)]:
 s,e=run(sys.executable,p/'five_tight.py',k,h)
 assert f'excess S6-orbits {orbits}' in s and f'no covers {k} {h}' in s
 print(s,end='')
with tempfile.TemporaryDirectory(prefix='proof5low-') as t:
 t=Path(t);run(os.environ.get('CXX','c++'),'-std=c++17','-O3',p/'enumerate_maximal.cpp','-o',t/'enum')
 h,e=run(t/'enum',5);assert 'traces=2629' in e;(t/'max5.tsv').write_text(h)
 env=dict(os.environ,CUBE_OUT=str(t),CUBE5_TABLE=str(t/'max5.tsv'),OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
 out,e=run(sys.executable,p/'enum5_k5.py',env=env)
 data=[json.loads(f.read_text()) for f in (t/'five5').glob('g*.json')];assert len(data)==34 and sum(len(d['solutions']) for d in data)==0
 print('k5: all 34 cut graphs, 0 covers of size 12')
print('PASS all f(5,k), 4<=k<=14:',expected)

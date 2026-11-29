"""Clean exact disk-independent replay for f(6,5)=14 and f(6,6)=16.
Needs Python 3, NumPy, SciPy, C++17. LP only proposes nonnegative integer test
weights; every rejection and candidate filtering step is integer. Compilers and
all intermediate tables are created in a fresh temporary directory.
"""
from pathlib import Path
import tempfile,os,sys,shutil,subprocess,json
from collections import Counter
p=Path(__file__).resolve().parent
def run(*args,env=None):
 z=subprocess.run(list(map(str,args)),env=env,text=True,capture_output=True,check=True)
 return z.stdout,z.stderr
def main():
 CXX=os.environ.get('CXX','c++')
 for k,n in [(5,14),(6,16)]:
  c=json.loads((p/f'upper-{k}-{n}-weight1.json').read_text());y=[sum(mu for b,mu in c.items() if sum((1-int(b[i])) for i in range(6) if x>>i&1)==1) for x in range(64)]
  assert len(c)>0 and y[0]==0 and min(y[1:])>=k and sum(c.values())==n
  print('positive original-point witness',k,n,dict(sorted(Counter(y[1:]).items())))
 with tempfile.TemporaryDirectory(prefix='small56-proof-') as t:
  t=Path(t);run(CXX,'-std=c++17','-O3',p/'enumerate_maximal.cpp','-o',t/'enum')
  h5,x5=run(t/'enum',5);h6,x6=run(t/'enum',6);assert 'traces=2629' in x5 and 'traces=223559' in x6;print(x5.strip(),x6.strip(),sep='\n')
  (t/'max5.tsv').write_text(h5);classes={}
  for ln in h6.splitlines():
   d,*v,ma=map(int,ln.split());a=tuple(sorted(v+[2*d-sum(v)]));classes[d,a]=0
  assert len(classes)==243;(t/'classes.txt').write_text(''.join(' '.join(map(str,[d,0]+list(a)))+'\n' for d,a in sorted(classes)))
  env=dict(os.environ,CUBE_OUT=str(t),CUBE5_TABLE=str(t/'max5.tsv'),OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
  for k,ng,ns in [(5,34,0),(6,102,24)]:
    out,err=run(sys.executable,p/f'enum5_k{k}.py',env=env)
    data=[json.loads(f.read_text()) for f in (t/f'five{k}').glob('g*.json')]
    assert len(data)==ng and sum(len(d['solutions']) for d in data)==ns
    print('n5',k,'graph-orbits',ng,'cover-envelopes',ns,'nodes',sum(d['nodes'] for d in data))
  shutil.copy(p/'charts6.py',t/'charts6.py');run(sys.executable,t/'charts6.py');assert sum(1 for _ in (t/'all144k6.txt').open())==144
  run(CXX,'-std=c++17','-O3',p/'lifts6.cpp','-o',t/'lift');s,err=run(t/'lift',t);assert 'zero extensions' in s and 'all 144' in s;print(s,end='')
 print('PASS: f(6,5)=14, f(6,6)=16')
if __name__=='__main__':main()

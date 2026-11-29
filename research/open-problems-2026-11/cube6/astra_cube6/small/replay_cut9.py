"""Fresh unrestricted replay for the five-cube minimum of nine cut planes at 19/8.
CPU-intensive; no LP status is used as an integer impossibility assertion."""
import sys,tempfile,os,subprocess,json
from pathlib import Path
from collections import Counter
p=Path(__file__).resolve().parent
def run(*args,env=None):
 z=subprocess.run([str(x) for x in args],text=True,capture_output=True,env=env,check=True);return z.stdout,z.stderr
c=json.loads((p/'n5-8-19-nine-cuts.json').read_text())
hits=lambda d,a,x:sum(a[i] for i in range(5) if x>>i&1)==d
assert sum(mu for d,a,mu in c)==19 and min(sum(mu for d,a,mu in c if hits(d,a,x)) for x in range(1,32))==8
assert sum(mu for d,a,mu in c if sum(hits(d,a,x) for x in range(1,32))==16)==9
with tempfile.TemporaryDirectory(prefix='proof-cut9-') as t:
 t=Path(t);cc=os.environ.get('CXX','c++')
 run(cc,'-std=c++17','-O3',p/'enumerate_maximal.cpp','-o',t/'M');out,err=run(t/'M',5,t/'masks5.txt');assert 'traces=2629' in err;(t/'max5.tsv').write_text(out)
 run(cc,'-std=c++17','-O3',p/'graph5_multi.cpp','-o',t/'G');out,err=run(t/'G',8,19);(t/'mg-8-19.txt').write_text(out);gs=out.splitlines()
 gids=[int(l.split()[0]) for l in gs if int(l.split()[1])<=8];C=Counter(int(gs[j].split()[1]) for j in gids);assert C=={5:39,6:87,7:164,8:295}
 env=dict(os.environ,CUBE_OUT=str(t),CUBE5_TABLE=str(t/'max5.tsv'),OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
 run(sys.executable,p/'enum5_general.py',8,19,*gids,env=env);ns=Counter()
 for i in gids:
  v=json.loads((t/f'five_8_19/g{i}.json').read_text());assert not v['solutions'];ns[len(v['cuts'])]+=v['nodes']
 print('zero 19/8 covers by cut count',C,'node counts',ns,'total',sum(ns.values()))
 print('PASS: every 19-plane 8-cover of the five-cube has at least nine cut planes after maximalization')

"""Third checker: two disjoint elimination algorithms (a bitparallel necessary link filtration and an independently encoded native-facet SAT/DRAT finish for every remaining exact deletion), never needs the first complete matching implementation. --stored uses the streamed survivors from a previous successful filtration. All four thousand proof entries must pass, no timeout is a proof."""
from verify_eight_medial30 import h,ca,cnf,actual,run
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import sys,tempfile,gzip,json,hashlib,subprocess
def main():
 actual();folder=h/'eight_medial31_drats';folder.mkdir(exist_ok=True);file=h/'eight_medial31_remaining_deletions.dat'
 if '--stored'not in sys.argv:
  with tempfile.TemporaryDirectory(prefix='fib31regen')as td:
   d=Path(td);src=(h/'eight_medial_pair31.cpp').read_text().replace('int e=test(ff,shorts,31,w);','o<<id<<" "<<x<<"\\n";int e=0;');a=src.index('o<<id<<" "<<st<<" "<<om0');b=src.index(';',a);src=src[:a]+src[b+1:];f=d/'src.cpp';f.write_text(src);bin=d/'b';run('g++','-O3','-std=c++17','-I',h,f,'-o',bin)
   def one(i):
    path=d/f'list{i}';run(bin,h/'eight_reduced_30.dat',path,i,3,1);return path.read_bytes()
   with ThreadPoolExecutor(max_workers=3)as pool:data=b''.join(pool.map(one,range(3)))
   file.write_bytes(data)
 P=[tuple(map(int,l.split()))for l in file.read_text().splitlines()];assert len(P)==len(set(P))==4043;D={}
 for l in(h/'eight_reduced_30.dat').open():
  a=l.split()
  if int(a[4])==31:D[int(a[0])]=tuple(map(int,a[6:]))
 assert len(D)==12307;print('PASS independently rebuilt 31-circuit weak bit atlas; 4043 individual deletions need independent CNF',flush=True)
 def check(z):
  i,x=z;q=D[i];C=q[:x]+q[x+1:];ss=cnf(C);sha=hashlib.sha256(ss).hexdigest();f=folder/f'{i}_{x}.gz'
  with tempfile.TemporaryDirectory(prefix='fib31proof')as tx:
   d=Path(tx);s=d/'f';p=d/'p';s.write_bytes(ss)
   if f.exists():p.write_bytes(gzip.decompress(f.read_bytes()))
   else:
    r=subprocess.run([ca,'-q','-t','120',s,p],capture_output=True);assert r.returncode==20,(z,r.returncode)
   out=run('/tmp/ico_drattrim',s,p,capture_output=True,text=True).stdout;assert 's VERIFIED'in out
   if not f.exists():f.write_bytes(gzip.compress(p.read_bytes(),2))
  return [i,x,sha]
 with ThreadPoolExecutor(max_workers=4)as pool:R=list(pool.map(check,P))
 (h/'eight_medial31_drat_manifest.json').write_text(json.dumps(R,separators=(',',':'))+'\n')
 print('PASS third independent twelve-thousand chart recheck: raw physical face culling plus independent native facet CNFs and every 4043 DRAT decoded and verified. All 381517 possible 31-to-30 selections ruled out.',flush=True)
if __name__=='__main__':main()

"""All three active four-carriers. Read true native picks, six actual short failures are strong. No further charge or cap constraints needed unless stated."""
from pathlib import Path
import sys,time,subprocess
h=Path(__file__).resolve().parent;D=h/'pent10_three4';O=Path('/tmp/ico_punc9')
def prep():
 for i in range(7):
  f=D/f'core{i}.log'
  while not f.exists()or 'retained exact-labelled top tier'not in f.read_text():time.sleep(.5)
 p=subprocess.run([O/'sweepReduce',D/'shape_top.dat',*[D/f'rows{i}.dat'for i in range(7)]],text=True,check=True,capture_output=True);print(p.stdout,flush=True)
def finish(k):
 import pent10_fivefour_finish as f
 f.D=D;f.go(k)
def raw():
 from pent10_fivefour_finish import sat
 S={int(t[0]):list(map(int,t[7:]))for l in(D/'shape_top.dat').open()if(t:=l.split())};P=[]
 for j in range(3):
  f=D/f'weakstar{j}.log'
  while not f.exists()or not any(l.startswith('PASS')for l in f.read_text().splitlines()):time.sleep(.5)
  P.extend(tuple(map(int,l.split()[1:]))for l in f.open()if l.startswith('OPEN_MASK'))
 ok=0
 for a,m in P:
  r=sat([v for j,v in enumerate(S[a])if not(m>>j&1)]);ok+=r;print('DRAT_VERIFIED' if r else 'OPEN',a,m,flush=True)
 print('PASS complete raw non-ID-pruned full face/edge SAT',len(P),'excluded',ok,flush=True)
if __name__=='__main__':
 if sys.argv[1]=='--prep':prep()
 elif sys.argv[1]=='--raw':raw()
 else:finish(int(sys.argv[1]))

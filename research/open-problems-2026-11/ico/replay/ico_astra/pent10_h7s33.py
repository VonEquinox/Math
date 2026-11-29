"""Every h=7,N=33 profile either has a five-point true carrier attaining five, or TWO distinct positive five-point carriers; exhaust the first by all five-infinity allowable sweeps, the second by the disjoint 5+5 and common-marked 4+4+1 charts including the unshared outsider. No six-orbit restricted assumption."""
from pathlib import Path
import subprocess,sys,time
h=Path(__file__).resolve().parent;D=h/'pent10_h7n33';O=Path('/tmp/ico_punc9')
def build():
 s=(h/'pent10_five_sweep.cpp').read_text().replace('h==6&&n>=36||h==7&&n>=34','h==7&&n==33');p=D/'sweep.cpp';p.write_text(s);subprocess.run(['g++','-O2','-std=c++17',p,'-o',O/'sw5h7n33'],check=True)
 s=(h/'pent10_five_four.cpp').read_text().replace('t==7&&n>=34||t==6&&n>=35','t==7&&n==33');p=D/'twofive.cpp';p.write_text(s);subprocess.run(['g++','-O1','-std=c++17',p,'-o',O/'qq55h7n33'],check=True)
def prep():
 F=[]
 for typ,ks in [('sweep',range(8)),('two',(0,2))]:
  for k in ks:
   f=D/f'{typ}{k}.log'
   while not f.exists()or not any('PASS weak-sweep region' in l or 'retained exact-labelled top tier' in l for l in f.read_text().splitlines()):time.sleep(.5)
   F.append(D/f'{typ}{k}.dat')
 p=subprocess.run([O/'sweepReduce',D/'shape_top.dat',*F],text=True,capture_output=True,check=True);print(p.stdout,flush=True)
def finish(k):
 import pent10_fivefour_finish as f
 f.D=D;f.go(k)
if __name__=='__main__':
 if sys.argv[1]=='--build':build()
 elif sys.argv[1]=='--prep':prep()
 else:finish(int(sys.argv[1]))

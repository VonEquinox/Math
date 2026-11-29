"""Full h=7,N=32 source cover: enumerate any five-line supplying five; every chart having a 5- and another >=4-line, regardless of how many each supplies; and any THREE four-carriers each supplying two by a distinct four-at-infinity source sweep. perturb.profiles shows these mutually overlapping families are exhaustive."""
from pathlib import Path
import sys,subprocess,time
h=Path(__file__).resolve().parent;D=h/'pent10_h7n32';O=Path('/tmp/ico_punc9')
def build():
 for tag,p,reps in [('s5',h/'pent10_five_sweep.cpp',[('h==6&&n>=36||h==7&&n>=34','h==7&&n==32')]),('s4',h/'pent10_three4/four_infty_sweep.cpp',[('h==6&&n==35','h==7&&n==32'),('if(h+ch>6)','if(h+ch>7)')]),('q54',h/'pent10_five_four.cpp',[('t==7&&n>=34||t==6&&n>=35','t==7&&n==32')])]:
  src=p.read_text()
  for a,b in reps:assert a in src;src=src.replace(a,b)
  f=D/(tag+'.cpp');f.write_text(src);subprocess.run(['g++','-O1','-std=c++17',f,'-o',O/(tag+'hn32')],check=True)
def waitprep():
 L=[]
 for tag,n in [('s5',8),('s4',8),('q54',7)]:
  for i in range(n):
   f=D/f'{tag}{i}.log'
   while not f.exists()or not any('PASS weak-sweep region' in l or 'retained exact-labelled top tier' in l for l in f.read_text().splitlines()):time.sleep(.5)
   L.append(D/f'{tag}{i}.dat')
 r=subprocess.run([O/'sweepReduce',D/'shape_top.dat',*L],capture_output=True,text=True,check=True);print(r.stdout,flush=True)
def finish(i):
 import pent10_fivefour_finish as f;f.D=D;f.go(i)
if __name__=='__main__':
 if sys.argv[1]=='--build':build()
 elif sys.argv[1]=='--prep':waitprep()
 else:finish(int(sys.argv[1]))

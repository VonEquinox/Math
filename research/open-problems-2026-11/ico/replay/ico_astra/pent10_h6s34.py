"""All h6,N34 active profiles are covered by a positive five-point carrier, or by two positive four-carriers. Use the three universal sweeps that separate marked intersection of the two fours from an unmarked 4-block event at infinity. The horizon-three group must really produce a positive, not necessarily two. As usual source counts are not exclusions until the real 30-mark test passes."""
from pathlib import Path
import sys,subprocess,time
h=Path(__file__).resolve().parent;D=h/'pent10_h6n34';P=h/'pent10_h7n31';O=Path('/tmp/ico_punc9')
def build(t):
 while not(P/(t+'.cpp')).exists():time.sleep(1)
 s=(P/(t+'.cpp')).read_text().replace('h==7&&n==31','h==6&&n==34').replace('if(h>7||!(possible[l][lo]>>(7-h)&1))','if(h>6||!(possible[l][lo]>>(6-h)&1))')
 assert 'h==6&&n==34'in s and '>>(6-h)&1' in s
 f=D/(t+'.cpp');f.write_text(s);subprocess.run(['g++','-O2','-std=c++17',f,'-o',O/(t+'h6n34')],check=True)
def prep():
 F=[]
 for t in('s5','flag','free'):
  for i in range(8):
   f=D/f'{t}{i}.log'
   while not f.exists()or 'PASS weak-sweep region'not in f.read_text():time.sleep(1)
   F.append(D/f'{t}{i}.dat')
 p=subprocess.run([O/'sweepReduce',D/'shape_top.dat',*F],capture_output=True,text=True,check=True);print(p.stdout,flush=True)
if __name__=='__main__':
 if sys.argv[1]=='--prep':prep()
 else:build(sys.argv[1])

"""Final original nine-native-direction stratum: both doubled axes have same orientation. Enumerate complete signed decoration/true width source checks for ALL allowed geometric charts (not just seven triples)."""
import sys,subprocess
from pathlib import Path
h=Path(__file__).resolve().parent;P=h/'nine_nondouble';O=h/'nine_allpure';O.mkdir(exist_ok=True)
def prepare():
 s=(h/'nine_one_opp/scan.cpp').read_text().replace('if(tri||mix!=1)return;','if(tri||mix!=0)return;');assert 'if(tri||mix!=0)'in s;p=O/'scan.cpp';p.write_text(s);subprocess.run(['g++','-O2','-std=c++17',p,'-o',O/'scan'],check=True)
def go(k):subprocess.run([O/'scan',P/f'ch{k}.dat',O/f'rows{k}.dat'],check=True)
def reduce():
 with(O/'allrows.dat').open('w')as f:
  for k in range(3):
   for l in (O/f'rows{k}.dat').open():f.write(l)
 subprocess.run([Path('/tmp/ico9sixpure/smallIso'),P/'charts.dat',O/'allrows.dat',O/'reduced.dat',O/'prov.dat',O/'rankcharts.dat'],check=True)
if __name__=='__main__':
 if len(sys.argv)==1:prepare()
 elif sys.argv[1]=='--reduce':reduce()
 else:go(int(sys.argv[1]))

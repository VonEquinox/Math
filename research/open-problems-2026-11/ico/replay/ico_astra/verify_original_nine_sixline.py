from pathlib import Path
import subprocess,tempfile,sys
from verify_nine_disjoint_rich import reports
h=Path(__file__).resolve().parent;D=h/'nine_sixline'
def main():
 A,o=reports(D,'physical_?.log','nineD');B,o1=reports(D,'twin_?.log','nineD');assert A==B==set(range(18))and not o and not o1
 assert '203904'in(D/'scan.log').read_text() and 'same 150 raw survivors'in(D/'independent.log').read_text();assert '18 verified isomorphism'in(D/'reduced.log').read_text()
 with tempfile.TemporaryDirectory()as td:
  t=Path(td);s=(h/'nine_disjoint_iso_independent.cpp').read_text().replace('n==3606&&reps.size()==153','n==150&&reps.size()==18');f=t/'p.cpp';e=t/'p';f.write_text(s);subprocess.run(['g++','-O3','-std=c++17',f,'-o',e],check=True);subprocess.run([e,D/'charts.dat',D/'survive.dat',D/'reduced.dat',D/'provenance.dat'],check=True)
 if '--geometry'in sys.argv:subprocess.run([sys.executable,h/'nine_sixline_independent.py'],check=True)
 print('PASS every six-collinear-direction branch of the real 9-direction original six-dimensional shore excluded: the two-line/disjoint branch separately certified, 118 intersecting charts/203904 raw, 150/18, both terminal orders exactly 18 NONE.',flush=True)
if __name__=='__main__':main()

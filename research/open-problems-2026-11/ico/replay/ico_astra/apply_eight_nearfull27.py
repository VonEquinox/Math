from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
from verify_nearfull_shore_frontier import first
h=Path(__file__).resolve().parent
def main():
 X=first();cond='||'.join('(need>='+str(n)+'&&!('+'||'.join(f'(small>={a}&&big>={b})'for a,b in sorted(X[n]))+'))'for n in [27,28])
 src=(h/'eight_axis_complete3.cpp').read_text().replace('if((need>=30','if('+cond+'||(need>=30');assert src!=(h/'eight_axis_complete3.cpp').read_text();(h/'eight_axis_nearfull27.cpp').write_text(src)
 with TemporaryDirectory()as d:
  exe=Path(d)/'v';subprocess.run(['g++','-O3','-std=c++17',h/'eight_axis_nearfull27.cpp','-o',exe],check=True);subprocess.run([exe,h/'eight_sign_three.dat',h/'eight_raw_30.dat',h/'eight_provenance_30.dat',h/'eight_axis_nearfull27.dat'],check=True)
 chk=(h/'verify_eight_axis_fullnative.py').read_text().replace('eight_axis_fullnative','eight_axis_nearfull27');(h/'verify_eight_axis_nearfull27.py').write_text(chk);subprocess.run(['python3',h/'verify_eight_axis_nearfull27.py'],check=True)
if __name__=='__main__':main()

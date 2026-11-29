from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
h=Path(__file__).resolve().parent
def main():
 src=(h/'eight_axis_fullnative.cpp').read_text().replace('small==3&&big<=13?th[big]:30','small==3?(big<=13?th[big]:big<=20?26:big<=27?27:min(30,big)):30');assert src!=(h/'eight_axis_fullnative.cpp').read_text();(h/'eight_axis_complete3.cpp').write_text(src)
 with TemporaryDirectory()as d:
  exe=Path(d)/'v';subprocess.run(['g++','-O3','-std=c++17',h/'eight_axis_complete3.cpp','-o',exe],check=True);subprocess.run([exe,h/'eight_sign_three.dat',h/'eight_raw_30.dat',h/'eight_provenance_30.dat',h/'eight_axis_complete3.dat'],check=True)
 chk=(h/'verify_eight_axis_fullnative.py').read_text().replace('eight_axis_fullnative','eight_axis_complete3');(h/'verify_eight_axis_complete3.py').write_text(chk);subprocess.run(['python3',h/'verify_eight_axis_complete3.py'],check=True)
if __name__=='__main__':main()

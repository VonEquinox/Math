from native_four_defect_orbits import get
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import subprocess,sys,tempfile,os
h=Path(__file__).resolve().parent
def go():
 D=[d for d,n,b in get()if b==1];S=(h/'original_twodef_direct.cpp').read_text().replace('[28]','[26]').replace('==28','==26').replace('int w=2;','int w=4;').replace('two defective antipodal local rows','four genuine one-dimensional defective rows');(h/'original_small4_direct.cpp').write_text(S)
 with tempfile.TemporaryDirectory(prefix='orig4')as td:
  ex=Path(td)/'co';subprocess.run(['g++','-O3','-std=c++20',h/'original_small4_direct.cpp','-o',ex],check=True)
  def one(d):
   k='_'.join(map(str,d));env=dict(os.environ,ICO_NATIVE_DEFECT=k);subprocess.run([sys.executable,h/'original_small_super_setup.py'],env=env,check=True,stdout=subprocess.DEVNULL);z=subprocess.run([ex,h/f'original_small_{k}_native_slacks.dat'],input=(h/f'original_small_{k}_superplanes.dat').read_text(),text=True,capture_output=True,check=True).stdout
   x=(h/f'original_small_{k}.log').read_text().split('family of four-sections, minimum ')[-1].split()[0];last=z.splitlines()[-1];assert 'PASS independent' in last and 'four genuine one-dimensional defective rows '+x+' 'in last
   print('PASS literal 32-entry signed heights over enlarged plane family',k,x,flush=True);return int(x)
  with ThreadPoolExecutor(max_workers=2)as p:R=list(p.map(one,D))
 assert R==[23,23,22,23,23,19,23,21,22,21,22]
 print('PASS every (720 literal) scalar four-defect family: 11 exact unrestricted canonical lower/upper values. Min=19 uniquely occurring in this family at the 60-member orbit (0,2,23,29); not a proof that 19 minimizes all four-dimensional outers.',flush=True)
if __name__=='__main__':go()

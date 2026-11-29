from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from native_three_defect_orbits import get
import os,sys,subprocess,tempfile
h=Path(__file__).resolve().parent
def go():
 os.chdir(h);orb=get();assert [(d,n)for d,n in orb]==[((0,6,9),60),((0,8,17),60),((0,8,20),20),((0,18,21),20)]
 s=(h/'verify_original_twodef_true_setup.py').read_text().replace('from original_twodef_extreme_setup import','from original_small_extreme_setup import').replace("h/'original_twodef_native_slacks.dat'","h/('original_small_'+os.environ['ICO_NATIVE_DEFECT']+'_native_slacks.dat')").replace("h/'original_twodef_extremal_planes.dat'","h/('original_small_'+os.environ['ICO_NATIVE_DEFECT']+'_planes.dat')").replace("h/'original_twodef_superplanes.dat'","h/('original_small_'+os.environ['ICO_NATIVE_DEFECT']+'_superplanes.dat')");(h/'original_small_super_setup.py').write_text(s)
 s=(h/'original_twodef_direct.cpp').read_text().replace('[28]','[27]').replace('==28','==27').replace('int w=2;','int w=3;').replace('global minimum two defective antipodal local rows','global minimum on three genuinely defective native rows');(h/'original_small3_direct.cpp').write_text(s)
 with tempfile.TemporaryDirectory(prefix='orig3scope')as td:
  f=Path(td)/'p';subprocess.run(['g++','-O3','-std=c++20','original_small3_direct.cpp','-o',f],check=True)
  def one(t):
   d,n=t;k='_'.join(map(str,d));e=dict(os.environ,ICO_NATIVE_DEFECT=k);subprocess.run([sys.executable,'original_small_super_setup.py'],env=e,check=True,stdout=subprocess.DEVNULL);s=subprocess.run([f,h/f'original_small_{k}_native_slacks.dat'],input=(h/f'original_small_{k}_superplanes.dat').read_text(),check=True,capture_output=True,text=True).stdout;last=s.splitlines()[-1];assert 'PASS independent 'in last;v=int(last.split('native rows ')[1].split()[0]);assert v==(22 if d==(0,8,17)else 20);print('PASS genuine three-defect',k,'literal orbit',n,'reconstructed full real min',v,flush=True);return v
  with ThreadPoolExecutor(max_workers=2)as p:list(p.map(one,orb))
 print('PASS every original rank-five four-section with at most three truly nonzero native balance defects needs at least 20 vertices (zero and antipodal two separately audited); all 160 possible genuine triples exact and complete.',flush=True)
if __name__=='__main__':go()

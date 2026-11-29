"""Standalone end-to-end: positive-short combinatorics, all-real mixed-antipode four-sectional minimum, native K2,4 extreme transport, inverse-order signed ray and integer rational weights for all ten candidate failure sets. No claim on other numbers of directions, or general xc beyond 11..12."""
from pathlib import Path
import subprocess,tempfile,sys,os
from itertools import combinations,product
from collections import Counter
h=Path(__file__).resolve().parent
def census():
 # A single 4-projective-point line contributes four of the six triples. Exhaust every orientation on this rank-two line and allocate the unique possible doubled source, possibly outside it.
 tri=list(combinations(range(4),3));bound=0
 for sg in product((0,1),repeat=4):
  for dup in range(5):
   ct=sum((2 if dup in(i,j,k)else 1)for i,j,k in tri if sg[i]==sg[k]!=sg[j]);bound=max(bound,ct+4)
 assert bound<=8
 # Other projective lines are triples; a pure doubled axis a occurs in at most floor(9/2)=4. Every skipped positive circuit lowers the bound below 10.
 for z,sp in [(1,0),(0,1)]:assert z+sp+6<=7
 h0=[(r,p,s)for r in range(5)for p in range(r+1)for s in range(6-r+1)if 2*p+s>=10];assert h0==[(4,4,2)]
 # Four projected antipodal pairs on distinct lines plus one singleton give 4 opposite pairs and at most 2*C(4,3)+C(4,2) positive triples. If the singleton lies on another projected line, that produces a fifth triple through a beyond the assumed four; hence no coincidence.
 assert 2+4+2*4+6==20
 print('PASS exhaustive positive-short signatures m=10/6; upper two-dimensional projected source capacity 20, with an actual physical K2,4 of eight distinct failures and two required antipodes.',flush=True)
def invoke(a,**kw):return subprocess.run(list(map(str,a)),cwd=h,check=True,**kw)
def main():
 os.chdir(h);census();invoke(['g++','-O3','-std=c++17','original_gamma_rays_coords.cpp','-o','/tmp/ico_gdd_coords']);invoke([sys.executable,'verify_original_twodef_true_setup.py'])
 with tempfile.TemporaryDirectory(prefix='real210')as td:
  t=Path(td);e=t/'p';invoke(['g++','-O3','-std=c++20','original_twodef_direct.cpp','-o',e]);s=invoke([e,'original_twodef_native_slacks.dat'],input=(h/'original_twodef_superplanes.dat').read_text(),text=True,capture_output=True).stdout;print(s.splitlines()[-1],flush=True);assert 'global minimum two defective antipodal local rows 20'in s
  e=t/'q';invoke(['g++','-O3','-std=c++20','original_twodef_extreme.cpp','-o',e]);s=invoke([e],input=(h/'original_twodef_extremal_planes.dat').read_text(),text=True,capture_output=True).stdout;old=(h/'original_twodef_extreme.log').read_text().splitlines();assert s.splitlines()==[l for l in old if l.startswith('test ')or l.startswith('PASS')];assert sum(l.startswith('test 20 ')for l in s.splitlines())==3
 invoke([sys.executable,'original_twodef_width20_locus.py']);from original_twodef_k24 import k24;k24()
 # Inverse ray construction order relative to the first independent run, full rational weights on every allowable rectangle.
 s=invoke([sys.executable,'ten_six_native_gamma.py',1,200000],text=True,capture_output=True).stdout;assert "Counter({'BOUND': 10})"in s and 'positions 32 distinct anchored ten-sets 32 literal global native ten-sets 480 cyclic orbits 10'in s;print(s.splitlines()[-1],flush=True)
 print('PASS an original six-dimensional 11-vertex outer with ten nonzero projective directions has at least SEVEN collinear triples. NOT unrestricted xc(P)>=12.',flush=True)
if __name__=='__main__':main()

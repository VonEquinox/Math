"""Independent proof-dossier validation for genuine width-eleven P-side 6D no-direct-source theorem. --deep reruns the most independent perturbation shape/geometry pass from scratch, plus the literal set csp. Does not repeat all old 151197 dictionaries or claim unrestricted xc."""
from pathlib import Path
from collections import Counter
from itertools import combinations
import re,sys,subprocess
h=Path(__file__).resolve().parent;D=h/'ten_zero';Z=h/'nine_zero9'
def rows(f):return f.read_text().splitlines()
def main(deep=False):
 assert 'union unique 151197 remaining 0'in(h/'eight_final_full_union.log').read_text()and 'first run 529 independent reverse circuit order 529'in(h/'eight_0757_final.log').read_text()
 assert 'same 150 raw survivors'in(h/'nine_sixline/independent.log').read_text()
 assert 'all 161632' in(h/'nine_intersect/independent_orders.log').read_text()and 'canonical signed nine-point supercatalog 78235'in(h/'nine_intersect/all_iso.log').read_text()
 primary=[];sec=[]
 for i in range(3):
  s=rows(Z/f'scan{i}.log')[-1];n=int(re.search(r'candidates (\d+)',s)[1]);x=int(re.search(r' 1:(\d+)',s)[1]);primary.append((n,x));assert not (Z/f'survive{i}.dat').read_bytes()
  q=rows(Z/f'physical_twin{i}.log')[0];sec.append(int(re.search(r'plane admissible (\d+)',q)[1]));assert 'max total source vertices incl zero 28' in q and 'cases reaching 30 0' in q
 assert sum(x for x,y in primary)==139888512 and sum(y for x,y in primary)==74167
 subprocess.run([sys.executable,h/'ten_zero_perturb_independent.py'],check=True)
 assert sum(1 for _ in(D/'survive.dat').open())==176 and sum(1 for _ in(D/'alt_survive.dat').open())==49
 probes=((D/'link.log','176 176 0'),(D/'link_independent.log','all rows 176'),(D/'alt_link.log','49 49 0'),(D/'alt_link_independent.log','all rows 49'))
 for p,s in probes:assert s in p.read_text(),p
 if deep:
  for cmd in [['ten_zero_shapes_alternate.py'],['ten_zero_alt_native_30.py'],['ten_zero_face_link_independent.py','alt_circuits.dat'],['ten_zero_face_link_independent.py']]:subprocess.run([sys.executable,h/cmd[0],*cmd[1:]],check=True)
 print('PASS original six-dimensional width11 true outer: NO direct E vertex, arbitrary projective-direction count. Nine directions raw alternative cap 28 incl zero against 30, on',sum(sec),'plane-valid enough-short raw records; ten directions: two-sided Euler/anti-chain capacity -> 2 line patterns, 176/176 and 49/49 contradictory face links in two real parameter covers, direct integer set replay. Other direction counts previously closed or trivially zero-free; not unrestricted xc.',flush=True)
if __name__=='__main__':main('--deep'in sys.argv)

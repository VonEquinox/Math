"""Write independently field-certified fractional exclusions for six deficient P vertices, on a deterministic shard of the true target H3 orbit list. No claim for LP-inconclusive classes."""
from pathlib import Path
from fractions import Fraction as Q
from partial_gamma_verify import go
from refined_cnf import here
from sys import argv
import json,time
ix=int(argv[1]);mod=int(argv[2]);seq=[(int(x[0]),list(map(int,x[1:])))for l in (here/'gale_stress6_orbit_list.dat').read_text().splitlines()if (x:=l.split())]
for n,(orb,D)in enumerate(seq):
 if n%mod!=ix:continue
 key='_'.join(map(str,D));path=here/f'partial_gamma_cones_{key}_1.json';cert=here/f'partial_gamma_cert_cones_{key}_1.json'
 while not path.exists():time.sleep(3)
 try:X=json.loads(path.read_text())
 except ValueError:time.sleep(2);X=json.loads(path.read_text())
 if sum(map(Q,X['weights']))<=11:print('no fractional witness',D,flush=True);continue
 if cert.exists():continue
 try:go(D,1,True,False)
 except Exception as e:print('no certified witness',D,repr(e),flush=True)

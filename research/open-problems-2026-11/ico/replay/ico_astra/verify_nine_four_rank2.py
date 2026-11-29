from pathlib import Path
import subprocess,sys,os
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
h=Path(__file__).resolve().parent;os.chdir(h)
def run(a,cap=False):
 q=subprocess.run([sys.executable,*a],check=True,text=True,capture_output=cap)
 if cap:return q.stdout
run(['verify_nine_four_short.py']);run(['nine_four_split_stress.py']);D=(h/'nine_four_triple_stress_tens.dat').read_text().splitlines();assert len(D)==47
def one(s):
 q=run(['nine_four_stress_gamma.py',str(s),'4','80000','0'],True);st=[l.split()[3]for l in q.splitlines()if l.startswith('RES ')];assert len(st)==len(D[s::4]) and 'PASS all stress-consistent' in q;return st
with ThreadPoolExecutor(max_workers=4)as p:R=sum(p.map(one,range(4)),[])
assert Counter(R)=={'BOUND':42,'NONE':5}
print('PASS opposite-order, exact weighted/native integer support covers for all 47 marked-stress survivor orbits; original six-dimensional eleven-vertex outer with nine transverse directions and exactly four collinear triples has true rhombic residual rank at most two.',flush=True)

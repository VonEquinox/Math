from native_four_defect_orbits import get
from original_four_double_endpoints import h,setup
from concurrent.futures import ThreadPoolExecutor
import subprocess,sys
def one(d):
 k='_'.join(map(str,d));setup(d);f=h/f'original_double_{k}_sample.log'
 with f.open('w')as out:subprocess.run(['/tmp/ico_double_sample','2'],stdin=(h/f'original_double_{k}_native.dat').open(),stdout=out,check=True)
 print(k,f.read_text().splitlines()[-1],flush=True)
with ThreadPoolExecutor(max_workers=2)as p:list(p.map(one,[d for d,n,t in get()if t==2]))

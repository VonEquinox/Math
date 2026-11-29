from native_four_defect_orbits import get
from original_double_polyhedra import h,mk
from concurrent.futures import ThreadPoolExecutor
import subprocess,sys,os
def run(d):
 k='_'.join(map(str,d));f=h/f'original_double_{k}_extreme.log';mk(d)
 with f.open('w')as o:subprocess.run(['/tmp/ico_double_ex',h/f'original_double_{k}_cones.dat','0','1'],stdin=(h/f'original_double_{k}_native.dat').open(),stdout=o,stderr=o,check=True)
 print(k,f.read_text().splitlines()[-1],flush=True)
with ThreadPoolExecutor(max_workers=2)as pool:list(pool.map(run,[d for d,n,b in get()if b==2]))

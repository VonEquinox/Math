from native_four_defect_orbits import get
from original_small_defect import h,subprocess,os
from concurrent.futures import ThreadPoolExecutor
import sys
I=[d for d,n,t in get()if t==1]
def do(d):
 k='_'.join(map(str,d));e=dict(os.environ,ICO_NATIVE_DEFECT=k);p=h/f'original_small_{k}.log'
 with p.open('w')as f:
  subprocess.run([sys.executable,'original_small_extreme_setup.py'],cwd=h,env=e,check=True,stdout=f,stderr=f)
  subprocess.run(['/tmp/ico_native_small'],stdin=(h/f'original_small_{k}_planes.dat').open(),stdout=f,stderr=f,check=True)
 l=p.read_text().splitlines()[-1];assert l.startswith('PASS direct');print(k,l,flush=True)
with ThreadPoolExecutor(max_workers=2)as p:list(p.map(do,I))
print('PASS all eleven scalar four-defect family physical exact signed-contact-plane optimizations',flush=True)

"""Finite (6,3) sweep: minority single raw source must be present in every
actual small-axis failed column. Its exact real balance equations constrain
all permitted exterior failure masks. Optional positive heights stay optional."""
from real_rays import *
from original_eleven_cone_game import A
from pathlib import Path
import subprocess,tempfile,json,sys
n=0;limit=9 if len(sys.argv)==1 else int(sys.argv[1])
K=[(sum(1<<i for i,x in enumerate(r)if x>0),sum(1<<i for i,x in enumerate(r)if x<0))for r in A]
with tempfile.TemporaryDirectory(prefix='ico_t10m3_')as t:
 e=Path(t)/'go';subprocess.run(['g++','-O3','-march=native',P/'t10_small3_minor.cpp','-o',e],check=True)
 out=[]
 for m,o,b,C in json.loads((P/'t10_r2_small_cycles.json').read_text()):
  if m.bit_count()!=4:continue
  n+=1
  if n>limit:break
  for h in ('7','8'):
   Z=C[h]
   inp=[*(x for p in K for x in p),m,int(h),len(Z),*Z]
   a=subprocess.run([e],input=' '.join(map(str,inp))+'\n',capture_output=True,text=True,check=True).stdout.replace('\\n','\n').splitlines()
   print('physical small 4 orbit',o,'exterior k',h,a[-1],flush=True)
   (P/f't10_small3_minor_{m}_{h}.dat').write_text('\n'.join(a)+'\n')

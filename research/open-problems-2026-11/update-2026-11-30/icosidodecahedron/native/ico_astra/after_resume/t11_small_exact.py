from real_rays import *
from original_eleven_cone_game import A
from collections import Counter
from itertools import combinations
import json,subprocess,sys,tempfile
S,_=data0();mask=tuple(sum(1<<i for i,z in enumerate(x)if z!=O)for x in zip(*S))
mode=sys.argv[1]if len(sys.argv)>1 else '24'
Q=Counter()
src=P/('t11_grid24_triangle_candidates.dat'if mode=='24'else 't11_pair_grid33_gamma_candidates.dat')
for l in src.open():
 d,f,*_=map(int,l.split());assert not d&f
 for r in ((8,)if mode=='24'else ((9,)if d.bit_count()==2 else (8,9))):
  for z in combinations([k for k in range(30)if f>>k&1],r):
   q=sum(1<<k for k in z)
   Q[d,q]+=1
print('actual pairs of receiver masks before small cone',len(Q),dict(Counter((d,f.bit_count())for d,f in Q)),flush=True)
EE=json.loads((H/'ten_nine/k6Native.json').read_text())['edge']
with tempfile.TemporaryDirectory(prefix='ico_small_exact_')as t:
 f=Path(t)/'go';subprocess.run(['g++','-O3','-march=native',P/'t11_small_exact.cpp','-o',f],check=True)
 I=[*(x for r in A for x in r),*(x for r in EE for x in r),*mask,len(Q)]
 for (d,q),n in sorted(Q.items()):I.extend((d,q,n))
 with (P/f't11_small_exact_{mode}_candidates.dat').open('w')as out:
  subprocess.run([f],input=' '.join(map(str,I))+'\n',text=True,stdout=out,check=True)

from itertools import combinations
from math import gcd
from pathlib import Path
import tempfile,subprocess
P=Path(__file__).resolve().parent
N=[(1,0,0),(0,1,0),(0,0,1),(1,1,1),(1,1,0),(1,0,1),(0,1,1)]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2]for i in range(3))
sgn=lambda z:(z>0)-(z<0)
L=set()
for a,b in combinations(N,2):
 c=cross(a,b);g=gcd(*c)
 if g:L.update(tuple(s*x//g for x in c)for s in (1,-1))
B={}
for k in (1,2,3):
 for R in combinations(L,k):
  z=tuple(map(sum,zip(*R)));h=tuple(sgn(dot(a,z))for a in N)
  if h[:4].count(0)<=1:B.setdefault(h,z)
print('every exact free ray chamber/face, allowed zeros<2',len(B),flush=True)
with tempfile.TemporaryDirectory(prefix='ico_four_one_')as d:
 exe=Path(d)/'go'
 subprocess.run(['g++','-O3','-std=c++17',P/'t10_generic_2dense_2pair_stage0.cpp','-o',exe],check=True)
 subprocess.run([exe],input='\n'.join(' '.join(map(str,x))for x in B.values())+'\n',text=True,check=True)

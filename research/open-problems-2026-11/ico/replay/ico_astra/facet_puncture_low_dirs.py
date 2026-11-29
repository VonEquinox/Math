from pathlib import Path
from itertools import combinations
import sys,subprocess
h=Path(__file__).resolve().parent;O=Path('/tmp/ico_punc9');O.mkdir(exist_ok=True);D=h/'puncture10'
def build():subprocess.run(['g++','-O3','-std=c++17',h/'facet_puncture_low_dirs.cpp','-o',O/'low'],check=True)
def charts(m):
 src=h/'nine_intersect'/'eight_all.dat' if m==8 else h/'seven_projective_sign_types.dat';n=8 if m==8 else 7;X=set();T=list(combinations(range(n),3));choose=[tuple(T.index(t)for t in combinations(e,3))for e in combinations(range(n),m)]
 for l in src.open():
  w=list(map(int,l.split()))[-len(T):]
  for I in choose:
   v=tuple(w[i]for i in I)
   if any(v):X.add(min(v,tuple(-j for j in v)))
 out=O/f'lowm{m}.dat';out.write_text(''.join(str(i)+' '+' '.join(map(str,t))+'\n'for i,t in enumerate(sorted(X))));return out
def run(m,need):
 p=charts(m);subprocess.run([O/'low',str(m),p,O/f'lowres{m}_{need}.dat',str(need)],check=True)
if __name__=='__main__':
 if len(sys.argv)==1:build()
 else:run(*map(int,sys.argv[1:]))

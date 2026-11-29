"""Proof verifier with no numpy/scipy/LP and independent check over all maximal rectangles (not just orbit reps)."""
import sys,json
from pathlib import Path
from collections import Counter
from itertools import combinations
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'ico_mining'))
from construct_ico import *
from residual_screen import div

def run():
 V,F=build();norm=lambda v,h:div(v,h); fields=[(3,(2,-1)),(5,(2,-1)),(3,(-1,1)),(3,(1,0)),(5,(1,0)),(3,(3,-1)),(3,(0,1)),(5,(0,1)),(3,(2,0)),(5,(2,0))];w=[35,16,0,0,1,3,0,15,0,5];n=32;m=30;cols=(1<<m)-1;sm=[];weight_byte=[];counts=Counter()
 for cells,(normvec,h,s) in F.items():
  sm.append(sum(1<<j for j,x in enumerate(s) if x!=O));t=[]
  for j,x in enumerate(s):
   if x==O:t.append(0);continue
   u=fields.index((len(cells),norm(x,h)));t.append(w[u]);counts[u]+=1
  weight_byte.append([tuple(sum(t[j+l] for l in range(6) if z>>l&1) for z in range(64)) for j in range(0,30,6)])
 S={cols}
 for pos in sm:S.update([z&pos for z in S]);
 # group-free exhaustive enumeration of exactly the maximal support rectangles: intersections of columns, close row side
 W=dict(); # row contribution to max-rectangle load via column-mask dynamic programming (C++ optional)
 out=Path('/tmp/ico_all_masks.txt');
 with out.open('w') as f:
  f.write(f'{len(S)} {len(sm)}\n');f.write(' '.join(map(str,sm))+'\n');
  for i in range(n):f.write(' '.join(str(a) for tab in weight_byte[i] for a in tab)+'\n');
  for c in S:f.write(f'{c}\n')
 assert [counts[i] for i in range(10)]==[120,60,60,120,120,60,120,60,60,60];demand=sum(counts[i]*w[i] for i in range(10));assert demand==6660;return demand
if __name__=='__main__':
 import subprocess
 out=run();h=Path(__file__).resolve().parent;subprocess.run(['g++','-O2','-std=c++17',str(h/'allrectangle_verify.cpp'),'-o','/tmp/ico_allrect_verify'],check=True);subprocess.run(['/tmp/ico_allrect_verify','/tmp/ico_all_masks.txt'],check=True)

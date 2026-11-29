"""Intrinsic native chord lower bound on the NUMBER of four-dimensional sources for any section W with 30 physical P extrema, irrespective of where all other crossing cells lie. In particular it transfers to any single-row puncture Q→W, where P-only C(p,q) cannot be used automatically. W!=P ensures 31 total section extrema. Finite graph census scaled separately for each source budget and uses window-free native secular equations."""
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from collections import Counter
from original16_final_graphs import program
import subprocess,sys,os
h=Path(__file__).resolve().parent;O=Path('/tmp/ico_punc4free');O.mkdir(exist_ok=True);D=h/'puncture10'
def prep(s):
 # <=s sources padded by repetitions or useless finite points, without adding any new geometry condition.
 t=(h/'original16_patterns.cpp').read_text().replace('q=16-z-p',f'q={s}-z-p').replace('q<10','q<=12').replace('N=16',f'N={s}');p=O/f'r{s}.cpp';e=O/f'r{s}';p.write_text(t);subprocess.run(['g++','-O3','-std=c++17',p,'-o',e],check=True)
 rs=(h/'original16_graph_reverse.cpp').read_text().replace('q=16-z-p',f'q={s}-z-p');p=O/f'rev{s}.cpp';r=O/f'rev{s}';p.write_text(rs);subprocess.run(['g++','-O3','-std=c++17',p,'-o',r],check=True);return e,r
def one(s,p,z):
 q=s-p-z;f=O/f'graph{s}_{p}_{z}.dat';subprocess.run([O/f'r{s}',str(z),str(p),f,'1'],check=True);return f
def native(s):
 shapes=[];hist=Counter();opens=[]
 for f in sorted(O.glob(f'graph{s}_*.dat')):
  for l in f.open():
   p,q,*c=map(int,l.split());
   try: (cost,(_,steps,rr,cc,*_))=program(p,q,c)
   except AssertionError:opens.append(l);continue
   shapes.append((p,q,steps));hist[p,q,p+q-rr-cc]+=1
 assert not opens,(len(opens),opens[:1]);fj=O/f'prog{s}.dat';fj.write_text(''.join(' '.join(map(str,[i,p,q,len(steps),*[z for t in steps for z in t]]))+'\n'for i,(p,q,steps)in enumerate(shapes)));print('all clique/unique-omission viable graphs for size',s,'assigned native-pole programs',len(shapes),'graph profiles',dict(hist),flush=True);e=O/f'pole{s}';subprocess.run(['g++','-O3','-std=c++17',h/'original16_pure_swap.cpp','-o',e],check=True);subprocess.run([e,h/'original16_native_maps.dat',h/'original16_native_seeds.dat',fj,'-1'],check=True)
def all(s):
 e,r=prep(s)
 for z in range(s-1):
  for p in range(1,(s-z)//2+1):
   q=s-z-p
   if z+p*q<31:continue
   f=one(s,p,z)
   if s<=12:subprocess.run([r,str(z),str(p),f],check=True)
 native(s)
if __name__=='__main__':all(int(sys.argv[1]))

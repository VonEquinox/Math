"""Replay the universal residual-rank obstruction for 6D 11-vertex P-sections, with no limit on the number of missing full circuits. --full first rebuilds the 5113-orbit exact support test from source."""
from positive_orbits import G,here
from itertools import combinations
from collections import Counter
from gale_partial_deformation import info
from left_fiber import ref
from partial_gamma_verify import go as dual
from verify_deformation_rectangles import verify
from pathlib import Path
import os,sys,subprocess,tempfile
H=Path(__file__).resolve().parent
def main():
 if '--full' in sys.argv:
  verify(30,[],True)
  with tempfile.TemporaryDirectory(prefix='ico_rank_replay_')as d:
   inp=Path(d)/'input';outside=Path(d)/'output';b=str(Path(d)/'run');subprocess.run([sys.executable,str(H/'six_failure_plane.py'),'allsets'],env={**os.environ,'ICO_SIX_FAILURE_INPUT':str(inp)},check=True)
   subprocess.run(['g++','-std=c++17','-O3',str(H/'six_failure_plane.cpp'),'-o',b],check=True)
   with inp.open('rb')as f,outside.open('wb')as g:subprocess.run([b],stdin=f,stdout=g,check=True)
   assert outside.read_bytes()==(H/'gale_six_failure_all.log').read_bytes()

 ls=(H/'gale_six_failure_all.log').read_text().splitlines();assert ls[-1]=='stress rank 0 all 5113 rank-one-residual support survivors 258 raw 27580 embeddings 1746';D=set();n=0
 for l in ls:
  w=l.split()
  if w[0]!='EMBED':continue
  masks=[int(x.split(':')[0])for x in w[8:]]
  if all(x.bit_count()<=2 for x in masks):continue
  D.add(tuple(map(int,w[2:8])));n+=1
 def orb(d):return {sum(1<<g[32+i]for i in d)for g in G}
 six=set.union(*(orb(d)for d in D));assert len(D)==4 and n==54 and len(six)==300
 # If seven distinct targets are exceptional, fix any six and use a true symmetry to move
 # them to their recorded orbit representative. The seventh point still ranges over all 24.
 for d in D:
  for j in set(range(30))-set(d):
   S=d+(j,);a=sum(1<<t for t in S);assert any((a^(1<<r))not in six for r in S)
 print('PASS: no seven-set has all its six-subsets in the 300 exceptional Γ-compatible triple-bearing sets.',flush=True)
 S,B,A,K=info();cyc=[]
 for d in sorted(D):
  r=len(ref([K[t]for t in d])[0]);cols=[t for t in d if len(ref([K[u]for u in d if u!=t])[0])<r]
  if cols:print('noncyclic six-set, cannot be true support of a stress dependency',d,'coloops',cols,flush=True);continue
  cyc.append(d);dual(list(d),1,True,True)
 assert len(cyc)==3
 print('PASS in any six-dimensional 11-vertex outer P section, the matrix of residuals of all 30 local rhombus balances has rank≥2: rank zero excluded by full Γ, rank one would give these contradictory six-sets. Does not decide general extension complexity.',flush=True)
if __name__=='__main__':main()

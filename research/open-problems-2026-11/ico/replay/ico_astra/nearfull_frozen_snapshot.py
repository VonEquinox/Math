"""Disjoint fast snapshot from a validated 2891-ID frozen frontier and only later independent per-dictionary eliminations; does not count any OPEN."""
from pathlib import Path
from collections import Counter
import sys
h=Path(__file__).resolve().parent
def now(include=True):
 R0=set(map(int,(h/'eight_focus0627_ids.dat').read_text().split()));assert len(R0)==2891 and 'PASS actually deduplicated cutoff 148306 2891'in(h/'eight_frontier_0627_independent.log').read_text()
 S={int(v[0].split('_')[1])for f in h.glob('eight_geometry_focus0627_*.log')for l in f.read_text().splitlines(keepends=True)if l.endswith('\n')and(v:=l.split())and v[-1]=='NONE'};assert S<=R0;R=R0-S
 A={int(t[0]):int(t[4])for l in(h/'eight_reduced_30.dat').open()if(t:=l.split())}
 if include:
  X={int(t[0])for l in(h/'eight_axis_nearfull27.dat').open()if(t:=l.split())and t[1]=='1'};assert len(X)==133460 and 'PASS exact source-shore native contact budget independently' in(h/'eight_axis_nearfull27.log').read_text()
  print('new net by >=27,28 true edges after geometry',len(R&X));R-=X
 print('PASS confirmed frozen R0',len(R0),'further directly exhausted geometry',len(S),'total excluded',151197-len(R),'remaining',len(R), sorted(Counter(A[i]for i in R).items()),flush=True);return R
if __name__=='__main__':now(len(sys.argv)==1)

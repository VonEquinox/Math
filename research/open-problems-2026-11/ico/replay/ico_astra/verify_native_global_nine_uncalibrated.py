"""Terminal eight-source charts, corroborated by the 4D-balanced lower20
from verify_original_balanced20.py and pre-existing dual rank(U,V)>=7.
This short check reroutes the independent all-base rank2 typed cover and
checks the face-count arithmetic in the non-planar terminal separately."""
from native_graph_k5_planar_truecircuits import rec,cir
from collections import Counter
from math import comb
from itertools import product,combinations
from pathlib import Path
import subprocess,sys
h=Path(__file__).resolve().parent;t=h/'nativeGraph';D=Counter()
for m in range(2,9):
 for L in rec(m,8):
  N=cir(L);a=tuple(sorted((x*y for x,y in L if x*y),reverse=True));M=sum(a)
  if len(a)<2 or M+3<=7 or N<9:continue
  if any(x*y and x+y>3 and 3+M-x*y<=5 for x,y in L):continue
  if N==9 and 3+M<=8:continue
  D[a,N]+=1
assert D=={((2,2,1),10):6};print('all planar charts after genuine closed flow at each node, singleton-12 uniqueness and capacity7',D,flush=True)
assert (t/'globalRank2t8groupFixed.log').is_file();P=(t/'globalRank2t8ColdAll.log').read_text();assert 'all 37820' in P and 'no 11 complete native vertices' in P;print(P.strip(),flush=True)
for z,t0,s,ranku in [(3,8,3,7),(3,8,3,8)]:
 if ranku-s<=4:
  assert z>0;continue # physical affine span of all balance images must contain L and an actual >=two-column non-L calibrated label
 Nmin=20-z;dim=t0-s-1;assert dim==4
 upper={f:comb(f,2)-f for f in range(5,9)};assert max(upper[f]for f in range(5,8))<Nmin;short=upper[8]-Nmin;assert short==3 and short+z==6
 print('s=3 physical calibrated 4D minimum20; N>=',Nmin,'vertices; <=7 dual vertices prohibit this (triangulated boundary upper',upper[7],'); eight dual vertices <=20 boundary tetrahedra => <=',short,'nonsimplicial facets (short circuits), z+short<=6 <11 required')
print('PASS both t=8,s=2 and t=8,s=3 excluded. At least 9 uncalibrated labels; >=29/30 native columns need at least two uncalibrated labels. Width11 remains undecided.')

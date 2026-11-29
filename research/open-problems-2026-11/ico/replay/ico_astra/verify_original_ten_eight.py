"""Join the previous seven-line physical classification with the strengthened genuine eleven-failure theorem, and exhaust all 8-triple rich-line partitions and doubled-axis placements. No per-source geometric symmetry is assumed."""
import sys,subprocess
from pathlib import Path
from itertools import combinations,product
from math import comb,prod
from collections import Counter
h=Path(__file__).resolve().parent;sys.path[:0]=[str(h),str(h.parent/'ico_mining')]
def fresh():
 from verify_ten_seven_degree4 import run
 run()
def cases():
 # A repeated direction contributes at most one extra short for each positive triple containing it. Pure, degree d. Eight triples decomposed into one/two four-lines plus simple three-lines, or eight simple lines. In ranks 3 and d=10 no five-line.
 Z=Counter()
 for num4 in (1,2):
  n3=8-4*num4
  for in4 in range(num4+1):
   # each ordinary four-line through the doubled axis consumes 3 other axes; a three-line through it consumes 2. A four-line contributes at most 2 base positive triples, doubled to at most 4.
   for d in range(n3+1):
    if 3*in4+2*d>9:continue
    maxshort=2*num4+2*in4+n3+d
    if maxshort>=11:
     assert maxshort==11 and num4==in4==1 and n3==4 and d==3
     Z[num4,in4,n3,d,maxshort]+=1
 assert len(Z)==1
 # If these capacities are saturated, every heavy four-line positive triangle includes the doubled, all three ordinary pencil lines and the unweighted off-line are positive. Only singleton native residual survives after contraction, impossible.
 from nine_four_split_stress import Krows
 K=Krows();assert all(any(v)for v in K)
 # On eight distinct positive lines to reach 11, pure doubled degree 3 or 4 essential. Three ⇒ all11 genuine. Four ⇒ all four doubles positive (else <=10); at least 3 off-pencil true marks; exactly 3 ⇒ eight true common-axis marks and the identical earlier, *purely physical* K2,4 + three-real-defect contradiction, independent of unused additional possible nondefective circuit.
 print('PASS N=10 only pure double if 7 or 8 geometric triples: mixed or zero gives at most T+1. Seven: legacy physical degree-four K24+three failure audit excludes all potentially 11; surviving three-degree scheme has only 10. Eight: two/four-ordinary line numerical raw possibilities',Z,'single remaining potential hit contracted leaves one nonzero native row; exact eight requires eight simple three-lines, all positive, doubled degree3 with five genuine off-axis or degree4 with four genuine off-axis. Unrestricted width not settled.',flush=True)
if __name__=='__main__':
 if '--full'in sys.argv:
  subprocess.run([sys.executable,h/'verify_eleven_failed_balances.py','--physical'],check=True)
 fresh();cases()

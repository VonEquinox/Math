from pathlib import Path
from subprocess import run
import sys
p=Path(__file__).resolve().parent;path=p/'hole';path.mkdir(exist_ok=True);modes={'first':('hole_first','lower_exact'),'ind':('hole_ind','low_replay')};flag=sys.argv[1];h,l=modes[flag]
for dd,v in [(4,7),(4,3),(5,7),(6,7),(7,7),(8,7)]:
 budget=3+dd*(2 if v==3 else 1);assert budget<12
 for single in ([0]if budget<10 else[1,1<<(v.bit_count()),0]):
  L=budget-10*bool(single)
  for B in range(L//2+1):
   f=path/f'{flag}-v{v}-d{dd}-p{single}-b{B}';hi=open(str(f)+'.log','w');err=open(str(f)+'-progress.log','w');run([str(p/h),str(v),str(single),str(dd),str(B),str(f)],stdout=hi,stderr=err,check=True);hi.close();err.close();lo=open(str(f)+'-low.log','w');run([str(p.parent.parent/l),str(f)+'-lower.in'],stdout=lo,check=True);lo.close();print(dd,v,single,B,Path(str(f)+'.log').read_text().split()[-1],Path(str(f)+'-low.log').read_text().splitlines()[-1],flush=True)
   if 'SAT 'in Path(str(f)+'-low.log').read_text():print('NATIVE CONSTRUCTION TO VERIFY',f,flush=True)
 print('COMPLETED SINGLE HOLE',dd,v,flush=True)

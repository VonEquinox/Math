"""Build only physical P target data; self-contained replacement for an unnecessary six-directions temporary dependency."""
from gamma_fast_verify import A,B,SS
from pathlib import Path
from itertools import combinations
from refined_cnf import O
def main():
 fac={tuple(i for i,v in enumerate(r)if v==O)for r in SS};ed={tuple(sorted(set(f)&set(g)))for f,g in combinations(fac,2)if len(set(f)&set(g))==2};fs=sorted(fac|ed);assert len(fac)==32 and len(ed)==60
 lines=['30 '+str(len(fs)),' '.join(str(sum(1<<j for j in v))for v in fs)]+Path('/tmp/ico_grid.dat').read_text().splitlines();Path('/tmp/ico_gall30.dat').write_text('\n'.join(lines)+'\n')
 with open('/tmp/ico_sixP_balances.dat','w')as f:
  for row in A:
   p=sum(1<<i for i,v in enumerate(row)if v>0);q=sum(1<<i for i,v in enumerate(row)if v<0);assert p.bit_count()==q.bit_count()==2;print(p,q,file=f)
if __name__=='__main__':main()

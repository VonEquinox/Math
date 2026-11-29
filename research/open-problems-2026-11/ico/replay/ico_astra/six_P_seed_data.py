from gamma_fast_verify import A,B,SS,here
from gale_sixline_data import go
from itertools import combinations
from pathlib import Path
from refined_cnf import O
def run():
 fac={tuple(i for i,v in enumerate(r)if v==O)for r in SS};edge={tuple(sorted(set(f)&set(g)))for f,g in combinations(fac,2)if len(set(f)&set(g))==2};F=sorted(fac|edge);pre=[f'30 {len(F)}',' '.join(str(sum(1<<v for v in p))for p in F)];pre+=Path('/tmp/ico_grid.dat').read_text().splitlines();Path('/tmp/ico_gall30.dat').write_text('\n'.join(pre)+'\n')
 go(30,30,40,'/tmp/ico_6pre30.dat');t=Path('/tmp/ico_6pre30.dat').read_text().splitlines();h=3+int(t[2]);i=h+1;W=[]
 keep={int(l.split()[0])for l in (here/'six_direction_slice_30.dat').read_text().splitlines()}
 for q in range(int(t[h])):
  z=t[i].split();id=int(z[0].split('_')[1]);n=int(z[1]);e=i+int(z[2+n])+3
  if id in keep:W.append(t[i:e])
  i=e
 assert i==len(t)and len(W)==len(keep)==126
 Path('/tmp/ico_6kept30.dat').write_text('\n'.join(t[:h]+[str(len(W))]+[l for b in W for l in b])+'\n')
 with open('/tmp/ico_sixP_balances.dat','w')as f:
  for row in A:
   pos=sum(1<<i for i,x in enumerate(row)if x>0);neg=sum(1<<i for i,x in enumerate(row)if x<0);assert pos.bit_count()==neg.bit_count()==2;print(pos,neg,file=f)
 print('Prepared 126 original-shore true-rank/circuit cases and exact signed balances.')
if __name__=='__main__':run()

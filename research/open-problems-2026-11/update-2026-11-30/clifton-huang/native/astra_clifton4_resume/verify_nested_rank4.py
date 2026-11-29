from pathlib import Path
from sys import argv
C=argv[1];records={'82c':204,'c0c':322,'c28':226}[C]
L=[tuple(map(int,s.split()[:2]))for s in Path(argv[2]).read_text().splitlines()]
assert len(L)==records and sum(m for _,m in L)==7415
for fn in argv[3:]:
 d=Path(fn).read_text().splitlines()
 assert len(d)==len(L)+1 and d[-1]=='TOTAL L=7415 live=0'
 for k,s in enumerate(d[:-1]):
  i,h,m,z,*_=map(int,s.split());assert i==k and L[k]==(h,m) and z==0
 print(f'C={C}: {records} complete physical reps, 7415 labelled hosts, no solutions ({fn}).')

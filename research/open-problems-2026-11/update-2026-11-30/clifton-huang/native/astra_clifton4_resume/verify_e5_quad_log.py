from pathlib import Path
import sys
M=[tuple(map(int,x.split()[:2]))for x in Path(sys.argv[1]).read_text().splitlines()]
assert len(M)==82 and sum(m for _,m in M)==3075
for fn in sys.argv[2:]:
 A=Path(fn).read_text().splitlines()
 assert len(A)==83 and A[-1]=='TOTAL L=3075 live=0'
 for i,l in enumerate(A[:-1]):
  ii,id,mu,t,*_=map(int,l.split());assert i==ii and M[i]==(id,mu) and t==0
 print(f'{fn}: 82 complete representatives, 3075 labelled hosts each model, 0 feasible')

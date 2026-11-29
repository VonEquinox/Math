from pathlib import Path
from sys import argv
host=[tuple(map(int,x.split()[:2]))for x in Path(argv[1]).read_text().splitlines()]
assert len(host)==159 and sum(v for _,v in host)==5190
for spec in argv[2:]:
 if spec not in ('1','4'): raise ValueError(spec)
 logs=[Path(f'sixinopt_m{spec}_0.log')]+[Path(f'sixin_exact_m{spec}_{i}.log')for i in range(4)]
 seen=set();total=0
 for fn in logs:
  L=fn.read_text().splitlines();s=0
  for line in L[:-1]:
   i,h,m,t,*_=map(int,line.split());assert host[i]==(h,m) and i not in seen and t==0
   seen.add(i);s+=m
  assert L[-1]==f'TOTAL L={s} live=0'
  total+=s
 assert seen==set(range(159)) and total==5190
 print(f'model {spec}: 159 distinct full real proper hosts, 5190 labelled, none feasible')

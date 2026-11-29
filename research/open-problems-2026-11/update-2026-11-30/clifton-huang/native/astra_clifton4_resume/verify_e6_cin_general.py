from pathlib import Path
import sys
params={'82c':(159,5190,80),'c0c':(491,5536,80),'c28':(97,2832,12)}
p=sys.argv[1]
cnt,lab,keep=params[p]
host=[tuple(map(int,x.split()[:2]))for x in Path(sys.argv[2]).read_text().splitlines()]
assert len(host)==cnt and sum(m for _,m in host)==lab
for log in sys.argv[3:]:
 d=Path(log).read_text().splitlines()
 assert len(d)==cnt+1 and d[-1]==f'TOTAL L={lab} passes={keep} live=0 reps={cnt}'
 alive=0
 for i,x in enumerate(d[:-1]):
  t=x.split();j,h,m,v=map(int,t[:4])
  assert j==i and host[i]==(h,m) and not v
  if len(t)>5:alive+=m
 assert alive==keep
 print(f'C={p}: {cnt} actual physical orbits covering {lab} labels; {keep} through support filter; 0 feasible ({log})')

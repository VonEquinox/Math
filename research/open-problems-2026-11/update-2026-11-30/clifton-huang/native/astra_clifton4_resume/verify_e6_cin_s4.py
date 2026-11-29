from pathlib import Path
import sys
m=[tuple(map(int,l.split()[:2]))for l in Path(sys.argv[1]).read_text().splitlines()]
assert len(m)==159 and sum(v for i,v in m)==5190
for f in sys.argv[2:]:
 L=Path(f).read_text().splitlines()
 assert len(L)==160 and L[-1]=='TOTAL L=5190 passes=80 live=0 reps=159'
 cand=0
 for i,s in enumerate(L[:-1]):
  t=s.split()
  k,h,mu,yes=map(int,t[:4])
  assert k==i and (h,mu)==m[i] and yes==0
  if len(t)>5:cand+=mu
 assert cand==80
 print(f'{f}: 159 physical hosts, 5190 labelled, 80 pass structural filters, 0 feasible')

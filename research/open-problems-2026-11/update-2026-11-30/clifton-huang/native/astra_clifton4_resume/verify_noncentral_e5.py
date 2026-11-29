from pathlib import Path
import sys
C=sys.argv[1]
expect={'c0c':2625,'c28':45630}[C]
data=Path(sys.argv[2]).read_text().splitlines();rows=[];j=0
while j<len(data):
 h,mu,t,n,np,*R=map(int,data[j].split())
 assert len(R)==n;rows.append((h,mu));j+=1+np
assert sum(mu for _,mu in rows)==expect
for m in (1,4):
 seen=set();tot=0
 for f in sys.argv[3:]:
  if f'_m{m}_' not in f:continue
  d=Path(f).read_text().splitlines();s=0
  for ln in d[:-1]:
   k,i,mu,yes,*rest=map(int,ln.split())
   assert k not in seen and rows[k]==(i,mu) and yes==0;seen.add(k);s+=mu
  assert d[-1]==f'TOTAL L={s} live=0';tot+=s
 assert seen==set(range(len(rows))) and tot==expect
 print(f'C={C} model {m}: {len(rows)} reps, {tot} labels, none feasible')

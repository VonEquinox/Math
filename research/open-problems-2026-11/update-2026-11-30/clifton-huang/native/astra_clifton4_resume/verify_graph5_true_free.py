from collections import Counter
from pathlib import Path
import sys
P=15;D=Counter();cases=set();nb=0
for ln in Path(sys.argv[1]).read_text().splitlines():
 a=ln.split()
 if a[0]=='BLOCK':
  id=int(a[1]);assert id==nb;nb+=1;B=[int(s,16)for s in a[3:]]
  continue
 if a[0]=='KEEP':
  t=int(a[1]);p=a.index('/');J,K=map(int,a[p+1:]);n=J+K
  R=list(map(lambda x:int(x,16),a[2:p]));assert len(R)==t and len(set(R))==t
  assert all(r.bit_count() in (4,6) and all((r&b).bit_count()%2==0 for b in B) for r in R)
  assert not (n==2 and t!=4)
  assert n<=3 or (P in B and n==4 and t==4)
  if t==3:assert P in B
  D[(t,n)]+=1;cases.add(id)
assert nb==15 and D=={(4,2):53,(4,3):56,(3,3):21,(4,4):18}
assert cases=={2,4,5,6,8,9,11}
print(f"{nb} graphic partition types checked; {len(cases)} remain; exact active/readable graphic packets {dict(sorted(D.items()))}.")

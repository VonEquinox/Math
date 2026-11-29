"""Only completed high queries; reconcile full count, no partial record and all target/upper/lower identifiers."""
from pathlib import Path
import sys
from collections import Counter
s,o=sys.argv[1:3];wanted=set(map(int,sys.argv[3:]))
def read(t):return Path(s+t).read_text().splitlines()
root=[int(l.split()[0])for l in read('.in')];log=[l for l in read('.log')if l.startswith('B ')];expected={j:int(l.split()[-1])for j,l in zip(root,log)if j in wanted};assert set(expected)==wanted
tv={};cnt=Counter()
for l in read('-targets.in'):
 z=l.split()
 if len(z)<4:continue
 try:n=int(z[-1]);gid=int(z[0]);k=int(z[2])
 except ValueError:continue
 if k in wanted:
  assert z[-2]=='H' and gid not in tv;tv[gid]=n;cnt[k]+=n
assert all(cnt[k]==v for k,v in expected.items()),(expected,cnt)
keys={(g,i)for g,n in tv.items()for i in range(n)}
for ext,ncol in [('-lower.in',58),('-upper.in',None)]:
 d={};off=Path(o+ext).open('w')
 for l in read(ext):
  z=l.split()
  if len(z)<2:continue
  try:k=tuple(map(int,z[:2]))
  except ValueError:continue
  if k not in keys:continue
  assert k not in d and (not ncol or len(z)==ncol);d[k]=True;print(l,file=off)
 off.close();assert set(d)==keys
print('reconciled completed high queries',expected,'total',len(keys))

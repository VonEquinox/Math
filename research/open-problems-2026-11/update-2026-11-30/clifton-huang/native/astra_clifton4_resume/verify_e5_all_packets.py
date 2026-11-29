from pathlib import Path
import sys
fn=sys.argv[1]
text=Path(fn).read_text().splitlines();seen={}
i=0
while i<len(text):
 id,mu,t,n,p,*R=map(int,text[i].split());assert len(R)==n and id not in seen
 seen[id]=(mu,t);i+=p+1
assert sum(mu for mu,t in seen.values())==71455 and len(seen)==1061
for name in ('1','4'):
 logs=[Path(x)for x in sys.argv[2:]if ('_m'+name+'_')in x]
 assert len(logs)==(3 if name=='1'else 5)
 found=set();total=0
 for fn in logs:
  pending=0
  d=fn.read_text().splitlines()
  for l in d[:-1]:
   _,id,mu,t,*left=map(int,l.split())
   assert id in seen and id not in found and seen[id][0]==mu and t==0
   found.add(id);pending+=mu
  assert d[-1]==f'TOTAL L={pending} live=0'
  total+=pending
 assert found==set(seen) and total==71455
 print(f'Model {name}: 1061 complete real physical representatives, 71455 labelled hosts, 0 feasible')

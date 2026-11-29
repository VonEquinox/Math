"""Small constructive library of actual 5D base rows. Never interpret exhaustion of this sample as lower proof."""
from pathlib import Path
from itertools import combinations
import sys,json,random
p=Path(__file__).resolve().parent;s=p.parents[2]/'small';K=int(sys.argv[1]);out=Path(sys.argv[2]);raw=[]
def phys(z):return [sum(1<<(v-1)for v in range(1,32)if sum(a[i]for i in range(5)if v>>i&1)==d)for d,a,n in z for j in range(n)]
for fn in s.glob(f'n5-{K}-*.json'):raw.append(phys(json.loads(fn.read_text())))
if K in(6,8):
 dn=s/('five6'if K==6 else'five_8_19')
 for f in sorted(dn.glob('g*.json')):
  z=json.loads(f.read_text());cut=[sum(1<<(v-1)for v in range(1,32)if ((v>>i)^(v>>j))&1)for i,j in z['cuts']]
  for sol in z['solutions']:raw.append(cut+sol)
if K==5:
 # Also take 5D 13-row all integral good covers, generated in optional side file.
 fn=Path('/tmp/euler-5d5-level-samples')
 if fn.exists():raw+=list(map(lambda l:list(map(int,l.split())),fn.read_text().splitlines()))
rng=random.Random(5050+K);rng.shuffle(raw);seen=set();J=[]
for rr in raw:
 t=tuple(sorted(rr))
 if t in seen:continue
 seen.add(t);assert min(sum(r>>(v-1)&1 for r in t)for v in range(1,32))>=K
 J.append(t)
out.write_text(''.join(' '.join(map(str,t))+'\n'for t in J));print('honest originals5',K,len(J),flush=True)

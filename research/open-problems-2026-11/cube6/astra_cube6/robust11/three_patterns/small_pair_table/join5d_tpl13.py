"""New five-dimensional exact ingredients for a real 6D constructive split. Uses independently verified 5D covers, not trial high-dimensional claims."""
from pathlib import Path
from itertools import permutations
import json,random,sys
p=Path(__file__).resolve().parents[3]/'small';t=Path(sys.argv[1]);goal=int(sys.argv[2]);rng=random.Random(2711519)
def phys(rows):
 return [sum(1<<(v-1)for v in range(1,32)if sum(a[i]for i in range(5)if v>>i&1)==d)for d,a,n in rows for j in range(n)]
def gen(grade,size,folder=None):
 R=[]
 for f in p.glob(f'n5-{grade}-*.json'):
  q=phys(json.loads(f.read_text()))
  if len(q)==size:R.append(q)
 if folder:
  for f in(p/folder).glob('g*.json'):
   z=json.loads(f.read_text())
   if z['solutions']:
    cut=[sum(1<<(v-1)for v in range(1,32)if ((v>>i)^(v>>j))&1)for i,j in z['cuts']]
    for w in z['solutions']:R.append(cut+w)
 return R
A=gen(6,14,'five6');B=gen(7,17,'five_7_17');P=gen(8,19,'five_8_19');Q=gen(5,13);S=gen(4,10);T=gen(9,21);cl=p.parents[1]/'astra_clifton4'
if cl.is_dir():
 for f in cl.glob('enum5g*.json'):
  z=json.loads(f.read_text());ss=[sum(1<<(v-1)for v in range(1,32)if ((v>>i)^(v>>j))&1)for i,j in z['graph_edges']]
  for w in z['solutions']:S.append(ss+w)
G=list(permutations(range(6)));mv=[]
for g in G:
 z=[sum(1<<g[i]for i in range(5)if v>>i&1)for v in range(32)];mv.append([0 if not v else 1<<((w^63 if w>>5 else w)-1) for v,w in enumerate(z)])
cache={}
def perm(m,i):
 key=m,i
 if key not in cache:cache[key]=sum(mv[i][v]for v in range(1,32)if m>>(v-1)&1)
 return cache[key]
print('real base pool',len(A),len(B),len(P),len(Q),len(S),len(T),flush=True);seen=set()
with t.open('w')as out:
 while len(seen)<goal:
  typ=rng.randrange(10);a,b=(A,B)if typ<7 else(S,T)if typ<8 else(Q,P);r=rng.choice(a);g=rng.randrange(720);v=tuple(sorted(r+[perm(m,g)for m in rng.choice(b)]))
  if v in seen:continue
  assert len(v)in(31,32) and min(sum(q>>(s-1)&1 for q in v)for s in range(1,32))>=13;seen.add(v);print(*v,file=out)
print('true sampled grade13 templates',len(seen),flush=True)

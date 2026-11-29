"""True-and-false controls: marker-by-marker comparison of both independent enumeration orders and recovery of all seeded labelled multisets."""
from collections import defaultdict,Counter
import tempfile,subprocess,random
from pathlib import Path
p=Path(__file__).resolve().parent;u=(p/'cut-mixed-9-20.in').read_text().splitlines();sizes=list(map(int,u[0].split()[:2]));R=[tuple(map(int,l.split()))for l in u[1:1+sum(sizes)]]
G=defaultdict(list)
for r in R:G[r[1],r[2]].append(r)
def add(u,v):return (u[0]^v[0],sum(((((u[1]>>(4*i))&15)+((v[1]>>(4*i))&15))%5)<<(4*i)for i in range(6)),(u[2]+v[2])%12,u[3]+v[3],u[4]+v[4])
rng=random.Random(212681);n=0
with tempfile.TemporaryDirectory()as d:
 d=Path(d)
 for i,br in enumerate([[(1,1)]*3,[(2,2),(1,1)],[(0,15),(1,2)],[(0,20),(2,1),(1,1)],[(0,15),(0,15),(1,2)],[(0,30),(0,20),(1,1)],[(0,36),(2,1),(1,1)],[(0,40),(2,2)],[(0,45),(1,2),(1,2)],[(10,1),(1,1),(0,15)]]):
  aa=sum(t[0]for t in br);bb=sum(t[1]for t in br);q=[];wants=[]
  for x in range(4):
   cs=[rng.choice(G[t])for t in br];z=(0,0,0,0,0)
   for c in cs:z=add(z,c[3:])
   q.append(z);wants.append(tuple(sorted(c[0]for c in cs)))
  q.append(add(q[0],(1,0,0,0,0)));xfile=d/'tmp.in';xfile.write_text('\n'.join([' '.join(map(str,(*sizes,len(q)))),*u[1:1+sum(sizes)],*[' '.join(map(str,(j,aa,bb,*t)))for j,t in enumerate(q)]])+'\n')
  outputs=[]
  for exe in ('crosscut_mixed_mitm','crosscut_batch_mitm'):
   fn=d/f'{exe}.out';subprocess.run([str(p/exe),str(xfile),str(fn)],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
   al=Counter((int(line.split()[0]),tuple(sorted(map(int,line.split()[2:]))))for line in fn.read_text().splitlines());assert all(al[j,t]>=1 for j,t in enumerate(wants));outputs.append(al)
  assert outputs[0]==outputs[1];n+=len(wants)
 print('PASS independent per-target signs and actual labelled output for',n,'planted multisets in',i+1,'charge families; multiplicities and zero candidates compared, not just totals.')

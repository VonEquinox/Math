"""Shard complete list of residual profiles, optionally skip only cases explicitly
closed in independently named supersets. Does not assert an incomplete cover."""
import sys,subprocess,threading
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
K=int(sys.argv[1]);M=int(sys.argv[2]);prefix=sys.argv[3];inp=Path(sys.argv[4]);row=Path(sys.argv[5]);out=Path(sys.argv[6]);cap=int(sys.argv[7]);cpu=int(sys.argv[8]);out.mkdir(exist_ok=False);done=set()
for fn in sys.argv[9:]:
 for l in Path(fn).open():
  a=l.split()
  if 'opt' not in a:continue
  if ('closed' in a and a[a.index('closed')+1]=='1' and a[a.index('yes')+1]=='0') or ('result'in a and a[a.index('result')+1]=='20'):done.add((int(a[0]),int(a[2])))
data=[]
with inp.open() as f,row.open() as w:
 for l in f:
  key=tuple(map(int,l.split()[:2]));x=w.readline();g,o,n=map(int,x.split());assert (g,o)==key;b=x+''.join(next(w) for _ in range(max(0,n)))
  if key not in done:data.append((l,b))
 assert not w.readline()
print('residual to certify',len(data),'shards',cpu,flush=True)
def run(i):
 d=data[i::cpu];j=out/f's{i}.in';r=out/f's{i}.rows';z=out/f's{i}.log';j.write_text(''.join(v for v,b in d));r.write_text(''.join(b for v,b in d))
 with z.open('w') as f:subprocess.run([str(Path('sig_search_fixed').resolve()),str(K),str(M),prefix,j,str(cap),r],stdout=f,check=True)
 y=[x.split() for x in z.open() if ' opt 'in x];assert len(y)==len(d) and all(tuple(map(int,l.split()[:2]))==(int(b[0]),int(b[2])) for (l,_),b in zip(d,y));return sum(b[b.index('closed')+1]=='1' and b[b.index('yes')+1]=='0' for b in y)
with ThreadPoolExecutor(max_workers=cpu) as ex:c=sum(ex.map(run,range(cpu)))
print('finished',c,'of',len(data),'residual')

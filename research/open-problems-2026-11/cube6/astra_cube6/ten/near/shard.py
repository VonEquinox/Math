from pathlib import Path
import subprocess,sys,concurrent.futures
src,base,prog,cap,n=sys.argv[1:];n=int(n);p=Path(__file__).resolve().parent;x=Path(base);x.mkdir(exist_ok=True);ls=Path(src).read_text().splitlines(True)
for i in range(n):(x/f's{i}.in').write_text(''.join(ls[i::n]));
def go(i):
 with (x/f's{i}.log').open('w') as f:subprocess.run([p/prog,'10','25','six10',x/f's{i}.in',cap,'g920.reg'],stdout=f,check=True)
with concurrent.futures.ThreadPoolExecutor(n) as e:list(e.map(go,range(n)))
keys=set();left=set();pos=0
for line in ls:keys.add(tuple(map(int,line.split(None,2)[:2])))
met=set()
for i in range(n):
 for l in (x/f's{i}.log').open():
  a=l.split()
  if 'opt' in a:
   k=int(a[0]),int(a[2]);assert k not in met;met.add(k)
   pos+=int(a[a.index('yes')+1]);
   if a[a.index('closed')+1]=='0':left.add(k)
if pos:print('Witness, do not use negative coverage:',pos);sys.exit(0)
assert keys==met and len(keys)==len(ls);(x/'open.in').write_text(''.join(l for l in ls if tuple(map(int,l.split(None,2)[:2])) in left));print('exhaustive keys',len(keys),'exact negative',len(keys-left),'open',len(left))

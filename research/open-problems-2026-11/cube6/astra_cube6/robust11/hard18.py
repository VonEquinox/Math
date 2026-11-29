"""Select genuinely not-yet witnessed native EXHAUSTED keys, after established pure-462 theorem. No cross-file index trust."""
from pathlib import Path
import re,collections
p=Path(__file__).resolve().parent
sec=(p/'p18-filtered.in').read_text().splitlines();n=int(sec[0]);V=[s for s in range(1,128)if s.bit_count()in(1,2,3)];W=[]
for l in sec[1:1+n]:
 s=list(map(int,l.split()))[10];W.append(sum((10,2,1)[v.bit_count()-1]for j,v in enumerate(V)if s>>j&1))
done=set()
for f in p.glob('p18*.log'):
 for l in f.read_text().splitlines():
  m=re.fullmatch(r'\d+ graph (\d+) profile (\d+) fail (\d+) (\d+) nodes \d+ (?:signature leaves \d+ )?status EXHAUSTED',l)
  if m:done.add(tuple(map(int,m.groups())))
out=[];keys=[]
for i,l in enumerate(sec[2+n:]):
 g,k,m,*r=map(int,l.split());u,v,N=r[m:m+3];q=r[m+3:];ts=q[::2]
 if (g,k,u,v)in done or any(W[t]!=60 for t in ts):continue
 out.append(l);keys.append((i,g,k,u,v))
stem=__import__('sys').argv[1]if len(__import__('sys').argv)>1 else'p18-hard';(p/(stem+'.in')).write_text('\n'.join(sec[:1+n]+[str(len(out))]+out)+'\n');(p/(stem+'.keys')).write_text('\n'.join(' '.join(map(str,k))for k in keys)+'\n')
print('remaining',len(out),collections.Counter(k[1]for k in keys))

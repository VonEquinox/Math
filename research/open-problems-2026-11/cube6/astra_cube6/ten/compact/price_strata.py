"""Read complete older high-type root strata, reconstruct the 63 actual hits, quote their independent triple-syndrome prices."""
from verify_seven_syndrome import *
from build_table import idx
from pathlib import Path
import struct,mmap,sys
P0=Path(__file__).resolve().parent;base=P0.parent
def run(cuts,raw,table,strata):
 N=3**15;cache={};freq=collections.Counter()
 for no,line in enumerate(strata):
  row=list(map(int,line.split()));q,total=row[:2];hits=[raw[n] for n in row[3:3+q]];h=25-cuts-q
  sbt=[sum(sum((z>>i)&1 for i,v in enumerate(V)if v.bit_count()==j)for z in hits)+h*(3,9,12)[j-1]+cuts*(2,10,20)[j-1]-10*sum(v.bit_count()==j for v in V)for j in (1,2,3)]
  assert sum(sbt)==total and min(sbt)>=0
  f={}
  for w in off:
   if w not in cache:cache[w]=sum(1<<i for i,v in enumerate(V)if (v&w).bit_count()%2)
   f[w]=sum(z.bit_count()-2*(z&cache[w]).bit_count()for z in hits)
  tt=target(f,sbt,off);t=sbt[2]
  if tt is None:freq[t,'basic',-1]+=1;continue
  cost=table[t%3*N+idx(tt)];freq[t,'survive'if cost<=t else 'fail',cost]+=1
 print('cuts',cuts,'strata',sum(freq.values()),'passed',sum(v for (t,s,c),v in freq.items()if s=='survive'),'hist')
 for key,c in sorted(freq.items()):print(*key,c)
if __name__=='__main__':
 raw=[x[0]for x in struct.iter_unpack('<Q',Path(__import__('os').environ.get('CUBE6_NONEDGE',str(base/'check-final-full-20261128/rawsmall/nonedge.bin'))).read_bytes())]
 with open(sys.argv[1],'rb')as f:
  t=mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ)
  for c in (8,9):run(c,raw,t,(base/f'short_sparse/s{c}.in').open())

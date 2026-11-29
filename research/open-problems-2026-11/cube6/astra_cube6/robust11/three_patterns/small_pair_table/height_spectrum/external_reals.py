"""Physical 6D masks of all maximal traces whose true loss can occur at height >=6, regardless of symmetry."""
from collections import Counter
from itertools import permutations
from pathlib import Path
import sys
def make(source):
 I=set()
 for l in Path(source).read_text().splitlines():
  d,*c,mask=map(int,l.split());I.add((d,tuple(sorted(c+[2*d-sum(c)]))))
 assert len(I)==243;seen={};cnt=Counter()
 for d,c in sorted(I):
  w=sum((10 if s.bit_count()==1 else 2 if s.bit_count()==2 else 1)*int(sum(c[i]for i in range(7)if(s>>i)&1)==d)for s in range(1,128)if s.bit_count()<=3);loss=60-w
  if loss>23:continue
  for t in set(permutations(c)):
   key=sum(1<<(s-1)for s in range(1,64)if sum(t[i]for i in range(6)if(s>>i)&1)==d);assert key not in seen;seen[key]=(d,t,loss);cnt[loss]+=1
 return seen,cnt
if __name__=='__main__':
 seen,cnt=make(sys.argv[1]);q=Path(sys.argv[2]);q.write_text(''.join(str(mask)+' '+str(d)+' '+' '.join(map(str,t))+' '+str(loss)+'\n'for mask,(d,t,loss)in sorted(seen.items())));print(len(seen),'maximal reals',sorted(cnt.items()))

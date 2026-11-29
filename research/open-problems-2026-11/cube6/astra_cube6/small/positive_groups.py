"""Create 3 genuine small positive controls for the grouped exact verifier.
No candidate restriction to the supplied witness: include all maximal non-cut
columns with each required layer signature. Known witnesses checked directly."""
import json,numpy as np,itertools
from pathlib import Path
from collections import Counter
p=Path(__file__).parent
S=[s for s in range(1,128) if s.bit_count()<=3];E=[(1<<i)|(1<<j) for i,j in itertools.combinations(range(7),2)]
masks=np.fromfile(p/'nonedge.bin',dtype='<u8');ix={int(v):j for j,v in enumerate(masks)}
t=np.stack([sum((masks>>i)&1 for i,s in enumerate(S) if s.bit_count()==z) for z in (1,2,3)],axis=1)
for K,M0 in [(7,19),(8,21),(10,26)]:
 src=json.load((p/f'upper-{K}-{M0}-weight1.json').open());M0=sum(src.values());G=0;gct=0;group=Counter();positive=Counter()
 for w,r in src.items():
  c=list(map(lambda q:1-int(q),w));h=sum(1<<i for i,s in enumerate(S) if sum(c[j] for j in range(7) if s>>j&1)==1)
  if h.bit_count()==32:
   e=sum(1<<j for j,x in enumerate(c) if x==1);assert e in E and r==1;G|=1<<E.index(e);gct+=r
  else:j=ix[h];group[tuple(map(int,t[j]))]+=r;positive[j]+=r
 d=[max(0,K-sum((e&s).bit_count()==1 for j,e in enumerate(E) if G>>j&1)) for s in S]
 assert all(sum(r*((int(masks[j])>>i)&1) for j,r in positive.items())>=v for i,v in enumerate(d))
 stem=p/f'group-positive-{K}';stem.with_suffix('.graphs').write_text(' '.join(map(str,[0,G,gct,1,0]+d))+'\n');n=len(group);jall=[];num=[0,0,n]
 for j,(typ,amt) in enumerate(sorted(group.items())):
  arr=np.where((t==typ).all(1))[0];num.extend((j,amt,len(arr)));jall.extend(map(int,arr))
 stem.with_suffix('.in').write_text(' '.join(map(str,num+jall))+'\n')
 print(K,M0,'cuts',gct,'nonedge profile',group,'original verified')

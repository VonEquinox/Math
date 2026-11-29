"""Transfer only under a checked actual slot permutation of all positive circuits, all dependent triples (including the four-rich flat), signed halves and the repeated pair. Covers every subset rank since the source rank is three. This does not use equality merely of positive hypergraphs."""
from pathlib import Path
from collections import defaultdict,Counter
import sys,json
p=Path(__file__).resolve().parent/'ten_rich10';n=int(sys.argv[1]);src={}
for l in(p/'allSource.dat').open():
 i,h,k,z,*v=map(int,l.split())
 if k!=n:continue
 X={(m,min(a,b),max(a,b))for m,a,b in zip(v[::3],v[1::3],v[2::3])}|{(3,-2,-2)};assert len(X)==z+1;src[i]=X
if len(sys.argv)==2:
 with(p/f'fullRequirements{n}.dat').open('w')as f:
  for i,H in src.items():print(i,3,len(H),*(x for t in sorted(H)for x in t),file=f)
else:
 cls=defaultdict(list)
 for l in(p/f'nativeMaps{n}.dat').open():
  i,k,*v=map(int,l.split());assert len(v)==11 and sorted(v)==list(range(11));cls[k].append((i,v))
 ids={};out={}
 for k,ls in cls.items():
  one,pm=ls[0];first=src[one]
  for i,m in ls:
   v=[pm.index(x)for x in m];F=[0]*2048
   for s in range(1,2048):b=s&-s;F[s]=F[s^b]|1<<v[b.bit_length()-1];
   X={(F[t],*(sorted((F[a],F[b]))if a>0 else(a,b)))for t,a,b in src[i]};assert X==first;ids[i]=one;out[i]=[one,v]
 assert set(ids)==set(src);(p/f'verifiedNative{n}.json').write_text(json.dumps(out,separators=(',',':')));print('PASS true physical chart isomorphisms on all unsigned/signed reported data: unique rich flat, duplicate axis, each positive/nonpositive circuit and both normal halves. Raw',len(src),'full model equivalences',len(cls),'multiplicities',dict(sorted(Counter(map(len,cls.values())).items())),flush=True)

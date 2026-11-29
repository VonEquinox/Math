"""Mathematical bridge instead of trusting either coordinate system: B=W-3E+3Y implies equality modulo three up to a full named permutation. Filter every independently audited signed B by the COMPLETE labelled S7 orbits of the last two W mod3 roots."""
from pathlib import Path
from itertools import permutations,combinations
from collections import Counter
import json,hashlib,sys
p=Path(__file__).resolve().parent;T=list(combinations(range(7),3));ti={s:i for i,s in enumerate(T)};perm=[tuple(ti[tuple(sorted(a[i]for i in t))]for t in T)for a in permutations(range(7))];assert len(perm)==5040
wanted=('744dc60eb8ac6dd3b44fa62c42100241e77511d1ca4f1382bafbf16d7dc849f4','c0b18ff66a343c8607d8e6b924db877f9698caecf6351cd487958540fa8a980a')
lut={};O={};source=p/'native1-cap27.log'
for line in source.read_text().splitlines():
 if not line.startswith('leaf '):continue
 h=hashlib.sha256(line.encode()).hexdigest()
 if h not in wanted:continue
 w=[0]*35
 for v in line.split()[5:]:
  t,r=map(int,v.split(':'));w[ti[t//100,(t//10)%10,t%10]]=r
 X={bytes(w[i]for i in a)for a in perm};cnt=int(line.split()[3]);assert len(X)==cnt and not(X&set(lut));lut.update({x:h for x in X});O[h]=(w,cnt)
assert set(O)==set(wanted)
args=sys.argv[1:];cat=Path(args[0]);out=Path(args[1]);out.mkdir(exist_ok=True);sums={h:Counter()for h in wanted};outputs={h:open(out/(h[:12]+'.pool'),'w')for h in wanted};counts=Counter();total=0;d=hashlib.sha256();coverage=Counter()
for l in cat.read_text().splitlines():
 if l.startswith('SUMMARY'):assert int(l.split()[-1])==total==96137;break
 d.update((l+'\n').encode());u=list(map(int,l.split()[1:]));assert len(u)==35 and sum(u)==15;total+=1;k=bytes(v%3 for v in u);coverage[sum(k)]+=1
 if k not in lut:continue
 h=lut[k];counts[h]+=1;sums[h][sum((max(0,-v)+1)//2 for v in u)]+=1;print(l,file=outputs[h])
else:raise RuntimeError('catalogue incomplete')
for h,f in outputs.items():
 print('SUMMARY 13 15 4 RESIDUE-RESTRICTED '+h+' integralB '+str(counts[h]),file=f);f.close()
print('PASS 96137 complete signed B from independent real inverse / 2 exact orbits of raw W. Payload sha256',d.hexdigest())
for h in wanted:print('bridge',h,'labelled-W-orbit',O[h][1],'unlabelled signed-B',counts[h],'mandatoryE histogram',sorted(sums[h].items()))
print('plain residue mass statistic across entire signed catalogue',dict(sorted(coverage.items())))

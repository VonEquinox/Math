"""Five orbit representatives + a hand geometric obstruction. No testing of candidate root maps."""
from itertools import combinations,permutations,combinations_with_replacement,product
from pathlib import Path
from collections import Counter
P=Path(__file__).resolve().parent;ns={};exec((P/'triple_tight_direct.py').read_text().split('cnt=Counter()')[0].split('@lru_cache(None)')[0],ns)
sheets=ns['sheets'];F=32767;tight=Counter()
def rec(i,l,a,b,c):
 if l==5:
  if b==F:tight[F^c]+=1
  return
 if l==4 and(a!=F or(F^b).bit_count()>8):return
 for j in range(i,len(sheets)):
  h=sheets[j];rec(j,l+1,a|h,b|(a&h),c|(b&h))
rec(0,0,0,0,0);assert sum(tight.values())==167 and len(tight)==147
P5=list(permutations(range(5)))
def sw(s,p):
 x=sum(1<<p[i]for i in range(4)if s>>i&1);return x if x<16 else 31^x
groups=[]
for g in P5:
 m=[sw(s,g)for s in range(1,16)];assert len(set(m))==15;groups.append(m)
def fm(t,m):return sum(1<<(z-1)for i,z in enumerate(m)if t>>i&1)
freq=Counter();sizes=Counter()
for t,c in tight.items():
 O={fm(t,g)for g in groups};assert O<=set(tight);freq[min(O)]+=c;sizes[min(O)]+=1
assert dict(freq)=={3007:5,3551:60,5879:60,16255:30,17903:12}
for t,nn in sorted(freq.items()):
 V={i for i in range(1,16)if t>>(i-1)&1}
 if t==3007:
  assert V==set([1,2,4,8]+[i|j for i,j in combinations([1,2,4,8],2)])
  w='four singleton roots and all pair sums are roots'
 else:
  x,y,z=next((x,y,z)for x,y,z in product(sorted(V),repeat=3)if not(x&y or y&z or x&z)and{x|y,y|z,x|y|z}<=V)
  w=f'four mutually equidistant planar points by X,Y,Z={x},{y},{z}'
 print(t,nn,'covers,',sizes[t],'tight sets:',w,flush=True)
print('PASS each tight-set obstruction has a hand real Euclidean proof, ∑orbit sizes=147, weighted covers=167')

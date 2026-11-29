from pathlib import Path
from itertools import combinations
from collections import Counter
p=Path(__file__).resolve().parent;T=list(combinations(range(7),3))
for i in (0,4,5,6):
 name=f'plant{i}';h=(p/f'{name}.jobs').read_text().split();k=int(h[1]);e=int(h[7]);A=[tuple(map(int,l.split()))for l in(p/f'{name}.native').read_text().splitlines()];D=Counter();E=Counter();Y=Counter()
 for r in A:
  typ=sorted((1-c for c in r if c!=1),reverse=True);t=tuple(v for v,x in enumerate(r)if x<=0)
  if typ==[3,1,1]:D[t]+=1
  if typ==[2,2,1]:E[t]+=1
  if typ==[2,1,1,1]:Y[tuple(v for v,x in enumerate(r)if x==0)]+=1
 B=[sum(sum(r[v]for v in t)==1 for r in A)-k+D[t]-2*E[t]+3*Y[t]for t in T]
 (p/f'{name}.signed-only').write_text('potential '+' '.join(map(str,B))+f'\nSUMMARY {k} {sum(B)} {e} planted true signed B only integralB 1\n')

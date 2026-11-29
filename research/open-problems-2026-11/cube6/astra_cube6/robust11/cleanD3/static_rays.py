from pathlib import Path
import json,math,functools
p=Path(__file__).resolve().parent;S=set()
for f in ['p17pure-rays.jsonl','p18dual-rays.jsonl','p19dual-rays.jsonl']:
 for l in (p.parent/f).read_text().splitlines():
  x=json.loads(l)[4];assert len(x)==63
  # Layer renormalization does not change a family: all its true sheet types/points totals on each layer are fixed.
  V=[s for s in range(1,128)if s.bit_count()<=3];basis={k:min(y for s,y in zip(V,x)if s.bit_count()==k)for k in (1,2,3)}
  x=[y-basis[s.bit_count()]for y,s in zip(x,V)];g=functools.reduce(math.gcd,x,0)
  if g:S.add(tuple(z//g for z in x))
ss=sorted(S);(p/'rays.txt').write_text(str(len(ss))+'\n'+''.join(' '.join(map(str,w))+'\n'for w in ss));print('native hash rays',len(ss))

"""Proof by eight actual constructions and exhaustive group-orbit mass. Works without trusting the search's type codes or bitsets."""
from pathlib import Path
from itertools import combinations_with_replacement,permutations
import json,sys
p=Path(__file__).resolve().parent;K=[1<<i for i in range(7)];ed=[s for s in range(128)if s.bit_count()==2]
U={tuple(sorted(z))for z in combinations_with_replacement(K,3)}|{tuple(sorted((i,j,e)))for i,j in combinations_with_replacement(K,2)for e in ed};assert len(U)==672
D=set();rows=[]
def comps(s,k):
 if k==1:yield (s,);return
 for x in range(s+1):
  for r in comps(s-x,k-1):yield (x,)+r
coeff=[tuple(1-v for v in b)for b in comps(5,7)]
for l in (p/'mixed-exchange.log').read_text().splitlines():
 z=l.split()
 if z[:1]!=['WIT']:continue
 u=tuple(sorted(map(int,z[3:6])))
 if u not in U:continue
 planes=[coeff[int(i)]for i in z[7:]];assert len(planes)==27
 marks=[]
 for mask in range(64):
  h=sum(sum(c[j]for j in range(6)if mask>>j&1)==1 for c in planes)
  if not mask:assert h==0;continue
  s=mask if mask.bit_count()<=3 else 127^mask;marks.extend([s]*max(11-h,0))
 assert tuple(sorted(marks))==u
 orbit=set()
 for pi in permutations(range(7)):
  def image(s):return sum(1<<pi[i]for i in range(7)if s>>i&1)
  orbit.add(tuple(sorted(image(s)for s in u)))
 assert orbit<=U
 if orbit&D:assert orbit<=D;continue
 D|=orbit;rows.append(dict(weak_small_sides=u,listed_orbit_size=len(orbit),native_coefficients=[c[:6]for c in planes],augmented_coefficients=planes));print('native exact marks',u,'orbit size',len(orbit))
assert D==U and len(rows)==8
out=p/'all-672-witnesses.json'
if '--write'in sys.argv:out.write_text(json.dumps(rows,separators=(',',':'))+'\n')
assert json.loads(out.read_text())==json.loads(json.dumps(rows))
print('PASS all eight actual families; all 672 multisets of two singleton marks and one more singleton or pair are feasible.')

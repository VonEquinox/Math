"""All genuine lower-dimensional 5-cube traces contained in a cut, sorted
by whether some maximal *noncut* envelope exists. Exact 4D affine rank used."""
from pathlib import Path
import itertools,collections
from all_realisable_four import C,xs
P=Path(__file__).resolve().parent;R=set()
for l in (P.parents[1]/'astra_clifton4/real_orbits5.tsv').open():
 d,*a,_=map(int,l.split())
 for b in set(itertools.permutations(a)):
  R.add(sum(1<<v for v in range(32) if sum(b[i] for i in range(5) if v>>i&1)==d))
assert len(R)==2629
cut=sum(1<<v for v in range(16,32));assert cut in R
non={m for m in R if m.bit_count()!=16};plane4=set()
for s in C:
 m=sum(1<<xs[j] for j in range(15) if s>>j&1)
 for f in range(16):plane4.add(sum(1<<(16+(v^f)) for v in range(16) if m>>v&1))
assert max(m.bit_count() for m in plane4)==8
unc=[s for s in plane4 if not any(s&~n==0 for n in non)]
print('all cut subtraces',len(plane4),'no maximal noncut envelope',collections.Counter(s.bit_count() for s in unc))
for s in unc:
 if s.bit_count()>=5:print(s>>16,[i for i in range(16) if s>>(16+i)&1])

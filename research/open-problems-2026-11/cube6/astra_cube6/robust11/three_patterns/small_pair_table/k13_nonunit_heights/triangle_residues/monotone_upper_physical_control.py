from pathlib import Path
p=Path(__file__).resolve().parent
exec((p/'monotone_upper_final17.py').read_text().rsplit('\ngo()',1)[0])
from itertools import combinations
HH=list(map(tuple,H));rows=[Rc.index(r)for r in HH];hi=[r for r in rows if any(r in F[i]for i in (0,1,2,4))];ds=[r for r in rows if r in F[3]];ys=[r for r in rows if r in F[5]];zs=[r for r in rows if r in F[6]]
assert len(rows)==32 and len(ds)==1
def sc(q):return 2*sum(v*(1-2*((mask(s)&q).bit_count()%2))for v,s in zip(base,S))
tar=[sc(0),[sc(mask(v))for v in P],[sc(v)for v in QQ],[sc(mask(v))for v in combinations(I,6)],base];stats=Counter()
# Same low() as terminal NO dissection, with exactly the true high row ids but no low row ids.
try:
 low(-1,tar,hi,stats,[(len(ds),len(ys),len(zs))])
except RuntimeError as e:
 assert str(e).startswith('REAL WITNESS')
else:raise AssertionError('did not restore actual lower layers')
print('PASS h5 nonzero terminal: low() with supplied true high rows, true single311 and ten2111 UP TO CHOICE not supplied; blind reconstruction checks native 128 sets including marked hole. Counts:',dict(stats))

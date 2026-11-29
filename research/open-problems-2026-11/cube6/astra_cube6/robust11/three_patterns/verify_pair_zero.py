from pathlib import Path
from collections import Counter
from itertools import combinations
import json
p=Path(__file__).resolve().parent;families=[((1,1),(1,1,-1,-1,0)),((1,-1),(1,0,1,0,0)),((0,0),(1,1,1,-1,0)),((0,0),(1,0,1,0,0)),((-1,1),(1,1,0,0,0))]
rows=[(1,1,0,0,0,0,0)]*3
for A,b in families:rows.extend(A+b[j:]+b[:j]for j in range(5))
assert len(rows)==28 and all(sum(v)==2 for v in rows)
d=json.loads((p/'pair-zero-28-native.json').read_text());assert Counter(rows)==Counter(tuple(z)for rhs,z in d['rows']if rhs==1)
H=[];q=3
for s in range(64):
 y=sum(sum(c[j]for j in range(6)if s>>j&1)==1 for c in rows);H.append(y);expected=0 if s in(0,3)else y
 assert y==expected,(s,y,expected)
assert H==d['hits'] and Counter(H)=={0:2,11:30,12:30,13:2};bb=(0,1,3,5,7,11,15,31);tables=[[sum(a*c[0]+sum(c[2+j]for j in range(5)if b>>j&1)==1 for c in rows)for b in bb]for a in(0,1)];assert tables==[[0,11,12,11,12,11,11,0],[13,12,11,12,11,12,12,13]];print('upper: 3 A cut + five C5-orbits of 5; native classes',tables,'64 point histogram',dict(Counter(H)),'.')
def ledger(mode,cases,ns):
 d=(p/f'pair-mitm-{mode}.log').read_text().splitlines();assert len(d)==cases+1;ls=[int(u.split()[-1])for u in d[:-1]];assert sum(ls)==ns
 t=(p/f'pair-mitm-{mode}-upper.log').read_text().splitlines();jk={int(u.split()[1]):(int(u.split()[4]),int(u.split()[9]),int(u.split()[-1]))for u in t};assert {i:x for i,x in enumerate(ls)if x}=={i:a for i,(a,b,c)in jk.items()} and all(c==0 for a,b,c in jk.values())
 return sum(b for a,b,c in jk.values())
assert ledger('bil',32,25480)==24 and ledger('biuni',34,702)==0 and ledger('uni',4,0)==0
z=(p/'pair-double-lattice.log').read_text();assert 'marked candidate triples 25500 lattice survivors 0' in z
N={};points=0
for l in(p/'pair-pure-mitm.log').read_text().splitlines():
 z=l.split();assert int(z[1])not in N;N[int(z[1])]=int(z[-1]);points+=int(z[z.index('tasks')+1])
O={}
for nm in ['first','mid','tail']:
 for l in(p/f'pair-pure-{nm}-upper.log').read_text().splitlines():
  z=l.split();g=int(z[1]);assert g not in O;O[g]=tuple(int(z[i])for i in(3,5,7))
assert set(N)==set(range(53)) and {i:k for i,k in N.items()if k}=={g:t[0]for g,t in O.items()} and sum(N.values())==5171645 and points==748
assert sum(v[1]for v in O.values())==153591 and not any(v[2]for v in O.values())
assert all(not(p/f'pair-pure-{s}-orient.in').stat().st_size for s in ['first','mid','tail'])
print('lower: all exceptional orbits, then all 53 pure-double bucket profiles/748 splits; 5,171,645 necessary lattice survivors, 153,591 exact mixed-fourth high matches, zero full fourth decompositions. PASS frozen ledger.')

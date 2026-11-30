"""Filter the two-large concurrent chart on the exact five-slot T stratum.

Do not infer a terminal physical exclusion just from this harmless cardinality audit.
"""
from replay_common import *
import json
p=(R/'t10_concurrent_large_m3_canonical.py').read_text()
G={**globals()};exec(p[p.index('def bits'):p.index('X0=[]')],G)
def read(f):
 A=[]
 for t,n,*z in json.loads((R/f).read_text()):
  w,C=z[:4],z[4:]
  a=tuple(sum(1<<j for j,q in enumerate(w)if q>>i&1)for i in range(10))
  u,c=min(G['encode'](C,a,p)for p in (False,True))
  A.append((t,n,u,c))
 return set(A)
for m in (2,3):
 X=read(f't10_concurrent_twodense_transverse5_exact_m{m}.json')
 Y=read(f't10_concurrent_twodense_transverse5_exact_cold_m{m}.json')
 D=json.loads((R/f't10_concurrent_twodense_transverse_small_m{m}_stage0.json').read_text())
 assert X==Y
 Y={(t,n,tuple(a),tuple(c)):i for i,(kind,t,n,a,c,H0,s0,ws)in enumerate(D) if sum(bool(w&8)for w in a)==5}
 P=[(i,t,n,a,c) for (t,n,a,c),i in sorted(Y.items()) if (t,n,a,c) in X]
 print('m',m,'exact isomorphism',len(X),'coarse T5 profiles',len(Y),'intersection',len(P),'by-actual-circuit',dict(sorted(Counter((n,t)for i,t,n,a,c in P).items())),flush=True)
 (R/f't10_concurrent_twodense_transverse5_exact_stage0_members_{m}.json').write_text(json.dumps(sorted(i for i,t,n,a,c in P),separators=(',',':'))+'\n')

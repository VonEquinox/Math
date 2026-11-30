from replay_common import *
def bits(n):return [i for i in range(n.bit_length())if n>>i&1]
import json
p0=(P/'verify_t11_pure8_plus4_independent.py').read_text()
exec(p0[p0.index('def min0'):p0.index('def det')])
C=Counter();D=[list(map(int,l.split()))for l in (P/'t11_seven_proper_carriers_candidates.dat').open()]
F={}
for q,f,k,*L in D:
 if (q,f) in F:continue
 w=gauge(q,f);F[q,f]=w;C[w]+=1
 if w=='live':print('physically possible small gauge after seven carriers',q,f,flush=True)
print('certain necessary seven carriers, independently exact strict gauge',dict(C),'live cases',sum(F[q,f]=='live' for q,f,*Z in D),flush=True)
(P/'t11_seven_survivor_small4.dat').write_text(''.join(' '.join(map(str,L))+'\n' for L in D if F[tuple(L[:2])]=='live'))

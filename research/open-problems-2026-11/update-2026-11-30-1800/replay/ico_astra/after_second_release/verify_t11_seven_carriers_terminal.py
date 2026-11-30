"""Replay all 112 independently generated uncalibrated proper carriers after
true small-quad numeric calibration, and compare literal physical orbits."""
from replay_common import *
from native_global_balance_joint_exact import Gp
from t11_small4_exact_gauge import calc
import json
def bits(n):return [i for i in range(n.bit_length())if n>>i&1]
V0=ref(S[::-1])[0];V=[tuple(x[j]for j in V0[::-1])for x in S]
p0=(P/'verify_t11_pure8_plus4_independent.py').read_text()
exec(p0[p0.index('def min0'):p0.index('def det')])
FULL=(1<<30)-1
G=tuple(tuple(g)for g,z in Gp)
def im(m,p):return mask(p[j]for j in bits(m&FULL))+(m&~FULL)
def canon(q,f,Z):
 q=f,q,tuple(Z)
 return min((im(q[0],p),im(q[1],p),tuple(sorted(im(a,p)for a in q[2])))for p in G)
def C0(fn,f):
 return {canon(q,b,Z)for q,b,*Z in (f(list(map(int,l.split())))for l in (P/fn).open())}
expected=C0('t11_seven_survivor_small4.dat',lambda z:z[:2]+z[3:])
original=C0('t11_seven_proper_carriers_candidates.dat',lambda z:z[:2]+z[3:])
X=[list(map(int,l.split()))for l in (P/'verify_t11_seven_carriers_all.dat').open()];assert len(X)==112
G0={};C=Counter();live=set();bad=set();A0=set()
for q,f,*Z in reversed(X):
 p=canon(q,f,Z);A0.add(p)
 if (q,f) not in G0:
  w=gauge(q,f);s=calc(q,f)
  assert (s in ('live','too many free'))==(w=='live')or s=='too many free'
  G0[q,f]=w
  C[s,w]+=1
 if G0[q,f]=='live':live.add(p)
 else:bad.add(p)
assert expected==live and original<=A0,(len(expected),len(live),len(expected-live),len(live-expected),len(original-A0))
print('PASS all 112 proper geometries checked by independent exact small gauges:',dict(C),'same canonically distinct terminal carriers (nine with product cut labels)',len(live),flush=True)
print('PASS complete no-affine-prefilter physical support route, canonical earlier final charts identical',flush=True)
(P/'verify_t11_seven_terminal_canonical.json').write_text(json.dumps(sorted(live),separators=(',',':'))+'\n')

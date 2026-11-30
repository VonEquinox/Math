#!/usr/bin/env python3
"""Exact coverage check on individually replayed h6/g6 simple-lane canonical charts."""
import json,collections,hashlib
T='t11_h6_g6_lowfive_joint_after_high186'
def jsonfile(x):return json.load(open(x))
def read(x,m='cid'):return {r[m]:r for r in map(json.loads,open(x)) if m in r}
G={x['cid'] for x in jsonfile('t11_h6_g6_lowfive_high_qphi_symm_charts.json')}
H=read('t11_h6_g6_lowfive_high_affine_value_direct_pass.log')
L=read(T+'_proof173_pass.log');A=read(T+'_anchor_proof4_pass.log');B=read(T+'_relay_proof5_pass.log')
assert all(r['status']=='PASS' for d in [H,L,A,B] for r in d.values())
assert len(G)==268 and len(H)==82 and len(L)==173 and len(A)==4 and len(B)==5
X=read(T+'_all_native_open7.log');Y=read(T+'_all_native_open7_cold.log')
assert set(X)==set(Y) and all(r['status']=='terminal' and r['tally']['basics']==r['tally']['fail'] for d in (X,Y) for r in d.values())
def word(r):return {json.dumps(w,separators=(',',':')) for w,j in r['stopped']}
assert all(word(X[c])==word(Y[c]) for c in X)
assert sum(d['tally']['basics'] for d in X.values())==17
P=set(A)|set(B)
Z=[set(H),set(L),P,set(X)]
assert [len(a) for a in Z]==[82,173,6,7]
assert sum(map(len,Z))==len(set.union(*Z)) and set.union(*Z)==G
O={
 'proof':'h6/g6 simple crossing cells; exact numerical and 30-column signed support terminal audit',
 'original_canonical':len(G),
 'high_exact_cone':len(H),'common_low_exact_cone':len(L),'anchor_or_shared_atom_relay':len(P),
 'all30_native_exact_support':len(X),
 'live':0}
print(json.dumps(O,separators=(',',':')))

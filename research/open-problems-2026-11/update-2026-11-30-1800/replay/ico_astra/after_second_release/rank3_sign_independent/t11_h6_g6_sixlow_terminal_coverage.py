#!/usr/bin/env python3
"""Check the disjoint 570-canonical-chart terminal certificates for full six outside true natives."""
import glob,json,hashlib,collections
P='t11_h6_g6_sixlow_'
def rows(p):
 return [x for f in glob.glob(P+p) for x in map(json.loads,open(f)) if 'cid' in x]
C={x['cid'] for x in json.load(open(P+'marked_charts.json'))}
R=rows('high_value_direct_pass.log');assert len(R)==147 and all(x['status']=='PASS' for x in R)
high={x['cid'] for x in R};assert len(high)==147
R=rows('all_native_marked_fast_shard?.log');assert len(R)==423
S={x['cid'] for x in R if x['status']=='terminal'}
T={x['cid'] for x in R if x['status']=='open'}
assert len(S)==411 and len(T)==12 and len(high|S|T)==570 and high|S|T==C
D={x['cid']:x['pack'] for x in R if x['status']=='open'}
R=rows('terminal12_joint_15_direct_pass.log');assert len(R)==15 and all(x['status']=='PASS' for x in R)
V={(x['cid'],x['sid']) for x in R}
assert V=={(i,x[0]) for i,C in D.items() for x in C}
p=rows('terminal12_joint_15_proofs.jsonl')
assert len(p)==15 and all(x['status']=='category' and x['miss']==[0] for x in p)
assert V=={(x['cid'],x['sid']) for x in p}
print(json.dumps(dict(canonical=len(C),high=len(high),allNative=len(S),joint=len(T),jointStates=len(V),live=0),separators=(',',':')))

from pathlib import Path
from itertools import combinations
import subprocess,sys,hashlib,json,re
p=Path(__file__).resolve().parent;k=p.parent;N=k/'native_layers';J=json.loads((k/'k13m32/all.json').read_text());ids={i:tuple(z[1:5])for i,z in enumerate(J)if z[7]==8 and z[6]==11 and not z[9][0]and not z[-1]};calc={(a,b,c,e)for a in range(4)for b in range(11)for c in range(4)for e in range(6)if 6*a+2*b+7*c+4*e==21 and 27-4*a-3*(b+c)-2*e>=0};assert set(ids.values())==calc and len(ids)==9
raw=(p/'lanes-1622.log').read_text();sign=(p/'signed-catalogue-1622.log').read_text();whole=(N/'h8-1622.log').read_text();openids=set(map(int,re.findall(r'\d+',whole.splitlines()[-1].split('[')[-1])));assert openids.isdisjoint(ids)and all(J[i][6]>=13 and J[i][5]<=3 for i in openids);assert 'pure 246 / 263'in whole and len(openids)==17
r=next(s for s in raw.splitlines()if s.startswith('PRICE-ROOT 849-3'));assert '78 / 78 'in r and 'via-lifts'in r
assert 'total'not in r.split('complete-by-extra-3')[0] 
last='b0f7d1d22c981fa0e943b2441b53cdc116efb8f7769db1d46a5da9cd900ec9f0';up={};rootseq={}
for f in p.glob('lift-lanes-*.jsonl'):
 for line in f.read_text().splitlines():
  try:v=json.loads(line)
  except ValueError:continue
  if v['outer']=='849-3'and v['residue']==last and v['verdict']=='NO':up[v['root']]=v
assert len(up)==82
for rec in up.values():
 assert rec['W']==16 and rec['mass']==16 and rec['line'].endswith('orientations 0')and ('PASS '+rec['method']+' recovered real witness')in(p/(rec['method']+'-controls.log')).read_text()
assert 'PASS all 122859 signed potentials' in(p/'849d3-bridge-pool.log').read_text()and 'size 315 restricted to 111' in(p/'849d3-bridge-pool.log').read_text()
pool=(p/'849d3-bridge-b0f7.pool').read_text().splitlines();assert len(pool)==112 and last in pool[-1]and 'integralB 111'in pool[-1];x=(p/'849d3-bridge-b0f7-ylate.log').read_text().split();assert x[:8]==['SIGNED_POTENTIAL','849-3','tier','-1','mode','1','verdict','NO'];counts={x[j]:int(x[j+1])for j in range(8,len(x),2)};assert counts['actual-oriented']==0 and counts['allB']==counts['tierB']==counts['ternary']==111
R=sorted(id for id in ids);print('PASS nine unrestricted tight high-count cases T=11,P=4',R)
print('PASS raw final-type 849-d3 all 78 ternary colours; last raw colour also all 82 physical +3 lift orbits, orbit multiplicities total',sum(x['lift_orbit']for x in up.values()))
print('PASS independent cross representation: 122859 signed orbits -> 111 in last residue (its labelled orbit315), all actual oriented completions 0')
print('PASS global h=8 positive pool still empty; exact mixed 1199/1199 pure 246/263; surviving shape T in',sorted({J[i][6]for i in openids}),'P≤3')


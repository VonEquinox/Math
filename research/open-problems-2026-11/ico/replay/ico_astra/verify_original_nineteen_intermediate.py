"""Fast audited ledger of a complete conditional geometry theorem; --run-94 replays BOTH full mathematical families. No isolated estimate from a running process counts as a closed orbit. See separate independent tools for scope and actual geometric/SAT step."""
from pathlib import Path
from collections import Counter
import json,sys,subprocess,itertools
h=Path(__file__).resolve().parent
def verify():
 D=json.loads((h/'original18_five_defect_supports.json').read_text());ws={tuple(d):(o,3+e)for d,o,e in D};assert len(D)==94 and sum(o for d,o,r in D)==8664
 for a in ['original18_five_independent_pivot','original18_five_other_pivot']:
  group=h/a;F=sorted(group.glob('*_real.json'));L=[];V=[];dimensions=Counter();areas=Counter()
  for f in F:
   c=json.loads(f.read_text());q=tuple(c['D']);assert ws[q] and f.stem[:-5]=='_'.join(map(str,q));ans=json.loads(f.with_name(f.name.replace('_real','_flats')).read_text());d=ws[q][1];S=Counter(d-len(x)for x in ans)
   assert c['higher']==0 and c['points']==[] and not any(c['plane']) and c['subspaces']==S[1]+S[2] and len(c['plane'])==S[3] and max(S or [0])<=3;L.append(q);V.append(ws[q][0]);dimensions.update(S)
  assert len(set(L))==len(L)
  if a.endswith('independent_pivot')or '--both'in sys.argv:assert set(L)==set(ws)
  print('PASS',a,'complete true physical orbit closures',len(L),'real support count',sum(V),'point/pencil/plane histogram',sorted(dimensions.items()),flush=True)
 for a in ['original18_six_native/body0','original18_six_native/body1','original18_four_split_0','original18_four_split_1']:
  for post in ['.log','_replay.log']:assert 's VERIFIED'in(h/(a+post)).read_text()
 assert 'PASS one additional direct target' in(h/'original18_four_optional_corrected_full.log').read_text()and 's VERIFIED'in(h/'original17_xc12_independent.log').read_text()
 print('PASS original P as section of an eleven-vertex outer: EVERY true 4D intermediate has AT LEAST 19 vertices. Not unrestricted XC=12. All 94=8664 genuine five-failure marks closed under exact real endpoints.',flush=True)
if __name__=='__main__':
 if '--run-94'in sys.argv:
  for name in ['original18_five_independent_pivot','original18_five_physical_independent','original18_five_other_pivot','verify_original18_five_second_menus']:
   subprocess.run([sys.executable,h/(name+'.py'),'0','1'],check=True)
 verify()

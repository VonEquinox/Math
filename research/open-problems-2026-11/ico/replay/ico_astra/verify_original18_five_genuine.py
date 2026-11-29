from original18_four_split_core import h,cases
import json
def run():
 for pr,termin in [('', '_real.json'),('oneextra','_one_direct_real.json')]:
  r=h/'original18_four_independent'
  fs=[f for f in r.glob('*'+termin)if pr or '_one_direct_'not in f.name];assert len(fs)==19
  b=[(f.name,v)for f in fs for v in json.loads(f.read_text())];assert len(b)==1 and b[0][0].startswith('0_1_2_3_')and b[0][1]=={'p':5,'q':8,'open':False,'beta':[['1','0'],['-1','-1'],['-1','-1'],['2','0'],['-2','-2']]};print('PASS all real four-defect supports',pr or 'all26cross','sole actual projective ray',b,flush=True)
 assert len(cases())==2
 for f in ['original18_four_split_0','original18_four_split_1','original18_six_native/body0','original18_six_native/body1']:
  for suf in ['.log','_replay.log']:assert 's VERIFIED' in(h/(f+suf)).read_text()
 assert 's VERIFIED'in(h/'original17_xc12_independent.log').read_text()
 D=json.loads((h/'original18_five_defect_supports.json').read_text());assert len(D)==94 and sum(row[1]for row in D)==8664
 print('PASS fixed split matrices and native-six geometry each twice DRAT VERIFIED; all remaining genuine five labels:',len(D),'orbits',sum(row[1]for row in D),'physical supports. Entire original xc 11 or 12.')
if __name__=='__main__':run()

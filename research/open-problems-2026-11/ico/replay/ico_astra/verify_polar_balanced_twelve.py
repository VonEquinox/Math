"""End-to-end restricted classification and inverse-section obstruction for the rank-one polar branch. Every selected template is constructive and rigid, both integer traversals complete; neither asserts uniqueness of arbitrary unbalanced 12-facet lifts."""
from verify_polar_rankone_six import run,h
from pathlib import Path
import subprocess,tempfile,sys
def main():
 run(['g++','-std=c++17','-O3','polar_gamma_dd.cpp','-lgmpxx','-lgmp','-o','/tmp/ico_polar_dd']);run([sys.executable,'verify_polar_value_capacity.py','replay','table'])
 with tempfile.TemporaryDirectory(prefix='ico_polar12class_')as tmp:
  t=Path(tmp);tab=t/'values';run([sys.executable,'polar_balanced_twelve_table.py',tab]);run([sys.executable,'polar_balanced_pair_templates.py']);tt='/tmp/ico_bal12_templates.dat'
  for impl,root,nodes in [('polar_balanced_plucker_nonstandard',4,9675),('polar_balanced_flow_plucker',8,8278)]:
   rules=t/('rule'+str(root));run([sys.executable,'polar_balanced_plucker.py',11,root,rules]);exe=t/impl;run(['g++','-O3','-std=c++17',impl+'.cpp','-o',exe]);o=run([exe,0,rules,tt],input=tab.read_text(),text=True,capture_output=True).stdout;print(o,end='',flush=True);last=o.splitlines()[-1];assert last.startswith('NONE ')and f'branches {nodes} 'in last and ('templates 15 'in last or 'geometrically-impossible 15 'in last)
  run([sys.executable,'polar_balanced_grouped_twelve.py'])
 print('PASS full classification: every balanced width-12 factorization with left ordinary rank at most six has one of the 15 forced pair-of-zone-generator systems up to per-label scales and permutation; each exists at rank six and has no external pencil of three disjoint chords. A 6D width-11 rank-one polar outer would therefore have at most FIVE source slots in its common residual plane.',flush=True)
if __name__=='__main__':main()

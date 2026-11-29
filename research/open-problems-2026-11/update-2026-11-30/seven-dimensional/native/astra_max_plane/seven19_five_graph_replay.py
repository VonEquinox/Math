"""From the seven-dimensional Cramer orbit list and native six-dimensional charge table, generate all 6414 spectral profiles, labelled options, and replay complete fixed-graph integer proof. Empty user-supplied directory, permit cold process to take minutes. Flags explicitly fixed."""
from pathlib import Path
import os,subprocess,sys,json,gzip
P=Path(__file__).resolve().parent;S=P.parent/'astra_cube6/small';C=P/'certificate_examples'
def run(dest,gs):
 dest=Path(dest).resolve();dest.mkdir(exist_ok=True,parents=True);env=os.environ.copy()
 for k in list(env):
  if k.startswith('SEVEN_'):env.pop(k)
 env.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',SEVEN_CHARGE_PATH=str(dest/'sixcharge'),SEVEN_SIX_TRUE_CUTS='7',SEVEN_NO_SIXCUT_LIFT='1',SEVEN_SEVERE_PAIR='1',SEVEN_TRIANGLE_ONLY='1')
 def cmd(a,f=None):subprocess.run(list(map(str,a)),cwd=dest,env=env,stdout=f,check=True)
 def comp(name,orig):
  exe=dest/name
  if exe.exists():return exe
  xp=dest/(name+'.cpp');inc='\n'.join('#include <'+h+'>'for h in 'algorithm array vector map set unordered_map unordered_set iostream fstream numeric cstdint cstdlib cstring cmath stdexcept tuple utility string cassert sstream functional limits queue bitset climits iterator chrono'.split());xp.write_text(orig.read_text().replace('#include <bits/stdc++.h>',inc).replace('#include<bits/stdc++.h>',inc));cmd(['c++','-O2','-std=c++17',xp,'-o',exe]);return exe
 cf=P/'seven_augmented_orbits.tsv';cmd([comp('cramer',P/'seven19_cramer_catalog.cpp'),cf]);charge=dest/'sixcharge'
 if not charge.exists():
  with charge.open('w')as f:cmd([comp('charge',P/'seven_projected_charge.cpp'),cf,S/'classes.txt'],f)
 tab=dest/'walsh-q';spec=dest/'p5spectra'
 if not tab.exists():cmd([sys.executable,P/'seven19_walsh_tables.py',tab])
 if not spec.exists():
  with spec.open('w')as f:cmd([comp('walsh',P/'seven19_walsh_fast.cpp'),5,tab],f)
 assert len(spec.read_text().splitlines())==6414
 for g in gs:
  j=dest/f'g{g}.json';cert=C/f'seven19_p5_g{g}.json.gz'
  if (C/f'seven19_p5_g{g}_pointprices.json.gz').exists():
   from seven19_pointpriced_graded import regenerate
   regenerate(g,dest,tab,spec,env);continue
  if (C/f'seven19_p5_g{g}_stages.json.gz').exists():
   from seven19_general_graded import regenerate
   regenerate(g,dest,tab,spec,env);continue
  if not j.exists():cmd([sys.executable,P/'seven19_graph4_collect.py',g,tab,spec,j])
  if g==220332032:
   table=json.load(gzip.open(C/'seven19_p5_g220332032_grades.json.gz','rt'));base=spec.read_text().splitlines();js=[j]
   for tier,marks in [(1,''),(2,'2'),(3,'23')]:
    ix=table[tier][0];sub=dest/f'p5star-stage{tier}';sub.write_text(''.join(base[k]+'\n'for k in ix));env['SEVEN_MORE_SIX_GRAPH']='1';env['SEVEN_MARKED_LABELS']=marks;f=dest/f'g{g}-s{tier}.json'
    if not f.exists():cmd([sys.executable,P/'seven19_graph4_collect.py',g,tab,sub,f])
    js.append(f)
   env.pop('SEVEN_MARKED_LABELS');env.pop('SEVEN_MORE_SIX_GRAPH');cmd([sys.executable,P/'seven19_star_graded.py',*js])
  elif g==218103940:
   ss=dest/'p5spectra409';ss.write_text(spec.read_text().splitlines()[409]+'\n');env.update(SEVEN_MARKED_LABELS='0245',SEVEN_MORE_SIX_GRAPH='1');j2=dest/f'g{g}409.json';cmd([sys.executable,P/'seven19_graph4_collect.py',g,tab,ss,j2]);env.pop('SEVEN_MARKED_LABELS');env.pop('SEVEN_MORE_SIX_GRAPH');cmd([sys.executable,P/'seven19_p5_special.py',j,j2])
  else:cmd([sys.executable,P/'seven19_fast_cert_audit.py',j,cert])
if __name__=='__main__':run(sys.argv[1],list(map(int,sys.argv[2:]))or[220201088])

"""The two remaining nontrivial degree-five conditioned proofs. Specify broom (six cuts) or fork (seven cuts). Other branches in degree-five theorem have direct short geometric proofs respectively earlier verified exclusion of the degree-five 8-cut graph. All paths relative to this file; integer-only with no discovery solver.
 Example: OPENBLAS_NUM_THREADS=1 python -B astra_max_plane/seven19_degree_four_replay.py fork /tmp/retry-fork
"""
from pathlib import Path
import os,subprocess,sys
from seven19_six_responder_replay import run as rank6
from seven19_seven_responder_replay import go as rank7
from seven19_six_bundles import compile0
from seven19_seven_bundles import go as b7
from seven19_crossbind_degrees import go as cross
from seven19_conditioned_price_batch import go as verify
P=Path(__file__).resolve().parent
def main(kind,tmp):
 z=Path(tmp).resolve();z.mkdir(parents=True,exist_ok=True);assert kind in('broom','fork');g=220334080 if kind=='broom'else 220333088;p=g.bit_count();ks=range(6,13)if p==6 else range(5,8);expected={7:(32,2),8:(8,0)}if p==6 else {5:(136,66),6:(15,0)};fc=P/'certificate_examples';cs=fc/('seven19_broom'if p==6 else'seven19_double_fork');al=z/'case';al.write_text(f'{g} {p}\n');qq=z/'bounds';qq.mkdir(exist_ok=True);assert not(z/'generic-q7').exists()and not(z/'q7').exists()
 if p==7:rank7(z,g,5,7);b7(z)
 else:compile0(z)
 for a,b in [('seven19_response_local.cpp','local'),('seven19_response_local_independent.cpp','cross-local')]:subprocess.run(['c++','-std=c++17','-O2','-march=native',P/a,'-o',z/b],check=True)
 for k in ks:
  d=z/f'{g}-{k}';L=19-p-k
  if p==6:
   if k>6:os.environ['EULER_QSUB']=str(qq)
   rank6(z,al,k,str(g));os.link(d/'qsub',qq/f'q{L}')
  dmp=d/'all-bundles';env=dict(os.environ,EULER_BUNDLE_DUMP=str(dmp));subprocess.run([z/'bundle',d,'--csp'],env=env,check=True);cross(d,k,dmp);n3,n4=expected.get(k,(0,0));assert (d/'x.key').stat().st_size==4*k*n3
  if not n3:continue
  subprocess.run([sys.executable,'-B',P/'seven19_fourfold_local.py',d],check=True);subprocess.run([z/'local',d,str(L),'x'],check=True);assert(d/'x.keep').stat().st_size==4*n4;subprocess.run([z/'cross-local',d,str(L),'x'],check=True)
  if n4:verify(d,cs,z/'native')
 print('PASS full',kind,g,'with every physical surviving core checked and bound to its independent terminal')
if __name__=='__main__':main(*sys.argv[1:])

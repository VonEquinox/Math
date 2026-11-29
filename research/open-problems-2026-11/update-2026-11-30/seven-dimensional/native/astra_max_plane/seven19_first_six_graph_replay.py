"""Rebuild from scratch full physical rows, all 1,701 quotients, all seven demand-downsets, and run both independent integer solvers for the first closed six-cut graph K1,5 disjoint K2. No witness cache and no seven-dimensional LP needed."""
from pathlib import Path
from seven19_six_responder_replay import run
from seven19_six_bundles import compile0
import subprocess,sys,os
P=Path(__file__).resolve().parent
G=220332033
def main(dst):
 p=Path(dst).resolve();p.mkdir(exist_ok=True,parents=True);assert not (p/'generic-q7').exists()
 al=p/'case';al.write_text(f'{G} 6\n') # only G is selected; complete original atlas NOT used by this proof
 compile0(p);out=[]
 for k in range(6,13):
  if k>6:os.environ['EULER_QSUB']=str(p/'bounds')
  run(p,al,k,str(G));d=p/f'{G}-{k}';left=13-k;q=p/'bounds';q.mkdir(exist_ok=True)
  os.link(d/'qsub',q/f'q{left}');c=(d/'count').read_text();assert c.rstrip().endswith('sections 0')
  re=subprocess.check_output([p/'bundle',d,'--csp'],text=True);assert re.rstrip().endswith('actual three-cubes 0');print(re,end='',flush=True);out.append(re)
 print('PASS first complete six-cut graph, two full integer enumerations, K=6..12')
if __name__=='__main__':main(sys.argv[1])

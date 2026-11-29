"""Physical seven-cut branches: contract each of seven real edges. Six mandatory others already remain genuine in the 6D optimum; every direction needs one further real-cut source. Every row supplies at most two directions. In the two-fork degree-five tree, both end edges require exclusive single directions, so K>=5, while arbitrary inclusion-minimal systems have K<=7. Does not assume that any other source is maximal."""
from seven19_response_rank_input import go as build
from pathlib import Path
import os,sys,subprocess
P=Path(__file__).resolve().parent
def go(dst,g,lo=5,hi=7):
 p=Path(dst);p.mkdir(exist_ok=True,parents=True);g=int(g);alleged=[220333088,186781712];assert(g.bit_count()==7 and g in alleged and int(lo)>=5)
 s=(P/'seven19_response_rank_early.cpp').read_text()
 for a,b in [('array<int,5>','array<int,7>'),('e==5','e==7'),('i<5','i<7'),('j<5','j<7'),('e<5','e<7'),('sing.resize(5)','sing.resize(7)'),('K=14-L','K=12-L'),('d<15-K','d<7-K'),('int mu=1;mu<','int mu=0;mu<'),('pc(m[e])-4','pc(m[e])-6'),('max(0,3-n0)','max(0,1-n0)')]:
  assert a in s;s=s.replace(a,b)
 (p/'seven.cpp').write_text(s);subprocess.run(['c++','-O2','-std=c++17','-march=native',p/'seven.cpp','-o',p/'seven'],check=True)
 for k in range(int(lo),int(hi)+1):
  l=12-k;d=p/f'{g}-{k}';st=Path(os.environ['EULER_QSUB'])if 'EULER_QSUB'in os.environ else None;q=p/f'q{l}'
  if st and not q.exists() and(st/f'q{l}').exists():os.link(st/f'q{l}',q)
  if not(d/'input').exists():build(d,g,l,q)
  for n in range(l+1,8):
   if not(d/f'q{n}').exists()and(p/f'q{n}').exists():os.link(p/f'q{n}',d/f'q{n}')
  y=subprocess.check_output([p/'seven',d,'minimal'],text=True);(d/'count').write_text(y);print(y,flush=True)
if __name__=='__main__':go(*sys.argv[1:])

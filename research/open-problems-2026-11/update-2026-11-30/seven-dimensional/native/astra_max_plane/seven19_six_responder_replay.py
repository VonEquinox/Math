"""Six-cut envelope, choose an inclusion-minimal real noncut subcover jointly supplying two NEW cut edges in each of the SIX one-step quotients. Reuse the audited dynamic programs on actual three-cubes, not any five-cut-specific spectra or numeric 7D price bank. K=6 entails six physical double triggers; K=7 allows five doubles plus two singles etc."""
from pathlib import Path
import sys,subprocess,os
from seven19_response_rank_input import go as build
P=Path(__file__).resolve().parent
def run(folder,atlas,k,*targets):
 z=Path(folder).resolve();z.mkdir(exist_ok=True,parents=True);k=int(k);assert 6<=k<=12
 g=[int(q.split()[0])for q in Path(atlas).read_text().splitlines()if q.split()[1]=='6'];assert len(set(g))==len(g)
 if targets:
  target=list(map(int,targets));assert len(set(target))==len(target) and set(target)<=set(g);g=target
 s=(P/'seven19_response_rank_early.cpp').read_text();s=s.replace('array<int,5>','array<int,6>').replace('e==5','e==6').replace('i<5','i<6').replace('j<5','j<6').replace('e<5','e<6').replace('sing.resize(5)','sing.resize(6)').replace('K=14-L','K=13-L').replace('d<15-K','d<12-K').replace('int mu=1;mu<','int mu=0;mu<').replace('pc(m[e])-4','pc(m[e])-5').replace('max(0,3-n0)','max(0,2-n0)')
 cc=z/'six.cpp';exe=z/'six'
 if not cc.is_file() or cc.read_text()!=s or not exe.is_file():
  cc.write_text(s);subprocess.run(['c++','-O3','-std=c++17','-march=native',cc,'-o',exe],check=True)
 for G in g:
  d=z/f'{G}-{k}';left=13-k;cache=z/f'generic-q{left}';stock=os.environ.get('EULER_QSUB')
  if stock and not cache.exists() and (gq:=Path(stock)/f'q{left}').is_file():os.link(gq,cache)
  if not (d/'input').exists():build(d,G,left,cache)
  if stock:
   for n in range(left+1,8):
    if not(d/f'q{n}').exists():os.link(Path(stock)/f'q{n}',d/f'q{n}')
  p=subprocess.run([exe,d,'minimal'],stdout=subprocess.PIPE,text=True,check=True);print(p.stdout,end='',flush=True);(d/'count').write_text(p.stdout)
if __name__=='__main__':run(*sys.argv[1:])

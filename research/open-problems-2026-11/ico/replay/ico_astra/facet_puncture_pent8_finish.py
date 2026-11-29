"""Exact 30-selected-source trace-only necessary search on the 889 residual loose choices, from 193,375. Reuse hard all-facet injective assignment instead of enforcing only one projected-side root signature on each set. Compare each extra position to real native facets in later layers if still needed."""
from pathlib import Path
import sys
from collections import Counter
h=Path(__file__).resolve().parent;D=h/'puncture10';O=Path('/tmp/ico_punc9')
def go(k,step):
 A={int(l.split()[1])for f in D.glob('pent8_bc?.log')for l in f.open()if l.startswith('OPEN')};done=set();log=D/f'pent8_native8_{k}.log'
 if log.exists():done={int(s.split()[1])for s in log.open()if s.startswith('checked')}
 s=(h/'facet_puncture_n31_face.py').read_text().replace('for rd in range(3):','for u in fs[0]:domains[u]={i for i in ix if c[i].bit_count()==4}\n for rd in range(5):');ctx={'__file__':str(h/'facet_puncture_n31_face.py'),'__name__':'a'};exec(s,ctx);fs=ctx['fs'];F=[tuple(f)for f in fs[1:]];assert len(A)==889, len(A);C=Counter()
 with log.open('a')as fout:
  for i,l in enumerate((O/'p8slack.dat').open()):
   if i<3:continue
   if i-3 not in A or (i-3)%step!=k or i-3 in done:continue
   a,*v=map(int,l.split());assert a==i-3
   r,n=ctx['cmp'](v,F);print('checked',a,r,n,flush=True,file=fout);C[r]+=1
 print('PASS finished shard',k,'new',dict(C),flush=True)
if __name__=='__main__':go(*map(int,sys.argv[1:]))

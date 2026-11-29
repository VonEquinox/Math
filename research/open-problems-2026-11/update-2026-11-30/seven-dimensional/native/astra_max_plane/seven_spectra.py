"""Native intersection spectra S8 orbits for linear capacity/layer arithmetic."""
from pathlib import Path
from collections import Counter
import sys
R=Path(__file__).parent
def collect():
 fp=R/'seven_layer_spectra.tsv'
 D={};f=(R/'seven_augmented_orbits.tsv').open();next(f)
 for l in f:
  den,s,z,w=l.rstrip().split('\t');a=tuple(map(int,s.split()));w=int(w);d=int(den)
  cnt=Counter({(0,0):1})
  for v in a:
   cnt+=Counter({(t+1,y+v):h for (t,y),h in cnt.items()if t<4})
  sig=tuple(cnt[t,d]//(2 if t==4 else 1)for t in range(1,5));D.setdefault(sig,(d,a,w))
 fp.write_text(''.join(' '.join(map(str,(*sig,d,*s,w)))+'\n'for sig,(d,s,w)in sorted(D.items(),reverse=True)));print(len(D))
if __name__=='__main__':collect()

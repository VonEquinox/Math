"""Cold certificate: 17/7 exactly 7 true cuts containing C6 require an opposite diagonal; the surviving opposite type has a native witness. No LP in replay."""
from pathlib import Path
import json,gzip,sys
import numpy as np
from five17_cycle_typed import make,P
from five17_cycle_support_replay import valid_counts
from seven19_orbit_proof import test
cy=[tuple(sorted((i,(i+1)%6)))for i in range(6)]
def run(src=None):
 D=P/'certificate_examples'/'five17_C6_short_chord_prices.json.gz'
 J,*_=make(cy+[(0,2)]);T=json.load(open(P.parent/'astra_cube6/small/sig5-7-17-7.json'))['types'];assert valid_counts(7)=={tuple(sorted((tuple(T[i]),n)for i,n in sig))for e,sig in J['profiles']}
 if src:
  src=Path(src);z=[json.load(open(src/f'case{k:04d}.json'))for k in range(len(J['profiles']))];assert all(b['st']=='NO'for b in z)
  with gzip.open(D,'wt',compresslevel=9)as f:json.dump([b['tree']for b in z],f,separators=(',',':'))
 z=json.load(gzip.open(D,'rt'));assert len(z)==len(J['profiles']);print('short-chord impossible',len(z),'profiles',sum(test(J,k,b)for k,b in enumerate(z)),'nodes',flush=True)
 # Independent 31-row evaluation. The native certificate does not need a catalogue.
 H=json.load(open(P/'certificate_examples'/'five_C6_c7_native.json'));native=np.array([[int(sum(a[i]for i in range(6)if s>>i&1)==d)for s in range(1,32)]for d,*a in H]);gg=[tuple(i for i in range(6)if a[i]==d)for d,*a in H if sorted(a)==[0]*4+[d]*2];assert sorted(gg)==sorted(cy+[(0,3)])and len(H)==17 and native.sum(axis=0).min()>=7;print('PASS opposite chord works, native minimum',native.sum(axis=0).min(),flush=True)
if __name__=='__main__':run(sys.argv[1]if len(sys.argv)>1 else None)

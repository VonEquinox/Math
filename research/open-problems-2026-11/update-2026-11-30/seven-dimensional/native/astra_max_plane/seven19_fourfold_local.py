"""Exact local input for the last five unknown sheets on EVERY four-dimensional Boolean quotient of eight augmented labels. Unlike a fractional dual, the 4D oracle must find an actual integer five-row cover (or exhaust all of them)."""
from seven19_backbone_local import parts
from four15_real_templates import F
from pathlib import Path
import numpy as np,sys
r=Path(sys.argv[1]);full=sorted(q>>1 for q in F if q and not any(q!=v and (v&q)==q for v in F));print('all maximal 4D sheets',len(full),flush=True);sp=[]
for p in parts(5):sp.append([min((z:=sum(p[i]for i in range(4)if s>>i&1)),255^z)-1 for s in range(1,16)])
assert len(sp)==1050
with (r/'local4.dat').open('wb')as f:
 np.array([len(full)],dtype='<i4').tofile(f);np.array(full,dtype='<u2').tofile(f);np.asarray(sp,dtype=np.uint8).tofile(f)

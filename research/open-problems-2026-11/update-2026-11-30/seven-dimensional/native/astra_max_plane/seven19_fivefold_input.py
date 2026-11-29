from seven19_backbone_local import parts
from pathlib import Path
from itertools import permutations
import numpy as np,sys
p=Path(__file__).resolve().parent;r=Path(sys.argv[1]);V=np.array([[s>>i&1 for i in range(6)]for s in range(1,32)],dtype=np.int16);H=set()
for l in (p.parent/'astra_clifton4/real_orbits5.tsv').read_text().splitlines():
 d,*a,_=map(int,l.split());A=np.array(sorted(set(permutations(a+[2*d-sum(a)]))));Q=np.packbits(A@V.T==d,axis=1,bitorder='little').view('<u4').ravel();H.update(map(int,Q))
assert len(H)==2629;L=[[min((m:=sum(q[i]for i in range(5)if j>>i&1)),255^m)-1 for j in range(1,32)]for q in parts(6)];assert len(L)==266
with (r/'local5.dat').open('wb')as f:np.asarray(sorted(H),dtype='<u4').tofile(f);np.asarray(L,dtype='u1').tofile(f)

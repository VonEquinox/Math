'''Final checks for the entire five-dimensional outer P-shore. The low-N CSP subcertificates are independently regenerable from NONUNIFORM_GALE.md. --full reruns every saved Γ-positive exact arithmetic witness too.'''
from pathlib import Path
from collections import Counter
import sys,json
from verify_deformation_checkpoint import main as missing
from verify_degenerate_grid6 import run as gsverify
H=Path(__file__).parent
def check():
 W={}
 for l in (H/'five_dimensional_P_dictionaries.dat').read_text().splitlines():
  nm,N,*s=l.split();C=tuple(map(int,s));assert int(N)==len(C)==len(set(C));W[nm]=C
 assert len(W)==1611
 files=[H/'gale_degen30run.log',H/'gale_retry30d2.log',H/'gale_cyclic30d3.log',H/'gale_quota30d3.log',H/'gale_tail30d3.log',H/'gale_all34_30.log',H/'gale_all35_30.log'];done=set()
 for f in files:
  for l in f.read_text().splitlines():
   a=l.split()
   if a and a[0]in W and a[-1]=='NONE':
    assert a[1]=='n,circuits'and a[2]=='30'and int(a[3])==len(W[a[0]]);done.add(a[0])
 assert all(nm in done for nm,C in W.items()if len(C)<=35);D=Counter();raw=Counter();rest=[]
 for nm,C in W.items():
  if len(C)<=35:continue
  q=[m for m in C if m.bit_count()<3];D[len(q)]+=1
  if len(q)<6:continue
  assert len(q)==6 and all(m.bit_count()==2 for m in q);G={};V=0
  for a in q:V|=a
  assert V.bit_count()==5
  from itertools import combinations
  blocks=[a for a in range(2048)if a&~V==0 and a.bit_count()==2 and set(u+v for u in [1<<i for i in range(11)if a>>i&1] for v in [1<<i for i in range(11)if(V^a)>>i&1])==set(q)]
  assert len(blocks)==1;rest.append((nm,len(C)));raw[len(C)]+=int(nm.split('_')[-1])
 print('verified all',len(W),'11-slot planar positive-circuit dictionaries: every N≤35 exhausted by stored necessary-condition CSP; N≥36 degenerate-profile count',dict(sorted(D.items())),'. With ≥6 required, only',Counter(N for nm,N in rest),'raw',raw,'each exactly a single 2×3 line.',flush=True);assert len(rest)==8
 gsverify(True)
 if '--full'in sys.argv:missing(5)
 else:
  lines=(H/'gale_deformation_checkpoint5.log').read_text().splitlines();assert any('PASS all sets of at most 5 missing' in l for l in lines)
 print('PASS no width-eleven five-dimensional bounded outer polytope has the regular icosidodecahedron P as a three-dimensional affine section. Polarity: its polar has no five-dimensional eleven-facet bounded projection. Does NOT rule out the converse shore, six-dimensional or higher cases, or fix unrestricted extension complexity.',flush=True)
if __name__=='__main__':check()

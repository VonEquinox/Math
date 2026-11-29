"""Expand all relevant outer IDs into the 7 native type counts; no subcase selected by parity or assumed symmetry."""
from pathlib import Path
import sys,json
p=Path(__file__).resolve().parent;X=p.parent/'k13m32';J=json.loads((X/'all.json').read_text());qpath=Path(sys.argv[1]);ids=list(map(int,sys.argv[2:]));jobs=[]
for i in ids:
 cf,a,b,c,e,P,T,h,G,R,loss,s=J[i];assert h==9 and not R[0] and not s
 for n in range(33):
  for y in range(33):
   z=32-a-b-c-e-n-y
   if z<0:continue
   if 6*a+5*(b+c)+4*(n+e)+3*y+2*z!=91:continue
   if 5*b+8*n+4*e+9*y+10*z!=269+P:continue
   if 10*c+4*n+12*e+12*y+20*z!=455+T:continue
   jobs.append((a+c+n+e+y,(f'{i}-{n}',13,9,a,b,c,n,e,y,z)))
jobs.sort();qpath.write_text(''.join(' '.join(map(str,s))+'\n'for _,s in jobs));print('full type signatures:',len(jobs),qpath)

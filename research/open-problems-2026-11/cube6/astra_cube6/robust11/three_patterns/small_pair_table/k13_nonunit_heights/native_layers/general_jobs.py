"""Generate and measure every native seven-type subcase and keep only cost-selected jobs for one batch; no partial aggregate is certified by this selector."""
from pathlib import Path
import math,json,sys
p=Path(__file__).resolve().parent;X=p.parent/'k13m32';J=json.loads((X/'all.json').read_text());h=int(sys.argv[1]);A=[]
for i,r in enumerate(J):
 cf,a,b,c,e,P,T,v,G,R,loss,s=r
 if h!=v or R[0]or a+c>4 or b>7 or P>6 or len(s)>1:continue
 if (X/f'{i}.done').is_file()or(p.parent/'transport9/receipts'/f'{i}.done').is_file():continue
 m=0 if not s else 1 if s[0]<2 else 2
 for n in range(33):
  z0=32-a-b-c-e-n;y=91+len(s)-6*a-5*(b+c)-4*(e+n)-2*z0;z=z0-y
  if min(y,z)<0 or 5*b+8*n+4*e+9*y+10*z!=260+h+P or 10*c+4*n+12*e+12*y+20*z!=455+T:continue
  fr=math.comb(104+n,n)*math.comb(104+e,e)*math.comb(69+y,y)/(720 if m else 5040)
  trials=math.comb(20+b,b)*math.comb(20+P,P)/32768
  # No time estimates are used by any proof: jobs which fail to finish generate no NO.
  cst=max(1,fr)*(1+max(trials,min(math.comb(20+b,b),math.comb(20+P,P))/32)*(21 if not m else 10)*(2**y))
  A.append((cst,(f'{i}-{n}',13,h,a,b,c,n,e,y,z,m)))
A.sort();nmax=int(sys.argv[2]);out=p/f'general-h{h}-mixedbudget.jobs';out.write_text(''.join(' '.join(map(str,s))+'\n'for _,s in A[:nmax]));print('all subtypes',len(A),'cost-selected for real computation',min(nmax,len(A)),'first:',[(s[0],int(c))for c,s in A[:15]],flush=True)

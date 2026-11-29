"""Synthetic verification of exact second-Walsh reconstruction; NOT a k-cover witness."""
from pathlib import Path
import numpy as np,subprocess
p=Path(__file__).resolve().parent;s=p.parent/'small';H=np.fromfile(s/'nonedge.bin','<u8');V=[x for x in range(1,128)if x.bit_count()<=3];E=[x for x in V if x.bit_count()==2];T=[x for x in V if x.bit_count()==3];low=[j for j,h in enumerate(H)if int(h).bit_count()<24][:5]
cut=[sum(1<<i for i,v in enumerate(V)if (v&e).bit_count()%2)for e in E[:10]];neg=[];ds=[0]*35
for j in range(10):
 t=T[(j*7+3)%35];f=127^t;allowed=[k for k in range(7)if f>>k&1];i=allowed[j%4];neg.append(sum(1<<a for a,v in enumerate(V)if (f&v).bit_count()-2*((v>>i)&1)==1));ds[T.index(t)]-=1
hh=cut+neg+[int(H[j])for j in low];ex=[sum(z>>i&1 for z in hh)-10 for i in range(63)];assert min(ex)<0
row=[0,5,0,*low]+[ex[i]for d in [1,2,3]for i,t in enumerate(V)if t.bit_count()==d]+ds
n=p/'synthetic-orient.in';n.write_text(' '.join(map(str,row))+'\n');r=subprocess.run([p/'orient10',n,'10'],cwd=s,capture_output=True,check=True,text=True);assert 'WITNESS rows 1'in r.stdout and 'CERT' in r.stdout;print('PASS: recovered entire planted 25-plane point function (signed residual allowed in this control); not a feasible 10-cover')

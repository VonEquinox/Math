from pathlib import Path
from itertools import permutations,combinations
from collections import Counter
import sys,hashlib,subprocess,re
p=Path(__file__).resolve().parent;case=sys.argv[1];prefix=sys.argv[2];out=Path(sys.argv[3]);T=list(combinations(range(7),3));q={v:i for i,v in enumerate(T)};src=next(l for l in(p/'native1-cap27.log').read_text().splitlines()if hashlib.sha256(l.encode()).hexdigest().startswith(prefix));key=hashlib.sha256(src.encode()).hexdigest();raw=[0]*35
for item in src.split()[5:]:
 a,n=map(int,item.split(':'));raw[q[a//100,a//10%10,a%10]]=n
O={bytes(raw[q[tuple(sorted(g[i] for i in v))]]for v in T)for g in permutations(range(7))};assert len(O)==int(src.split()[3])
job=next(l for l in(p/'degrees-wide.jobs').read_text().splitlines()if l.startswith(case+' '));_,k,h,a,b,c,d,e,y,z=job.split();k,h,a,b,c,d,e,y,z=map(int,[k,h,a,b,c,d,e,y,z]);tr=10*c+4*d+12*e+12*y+20*z-35*k;L=tr+d-2*e+3*y;n=int((p/f'signed-L{L}E{e}.audit').read_text().split(' unlabelled ')[1].split()[0]);true=0;kept=0;hash0=hashlib.sha256();types=Counter()
with out.open('w')as f:
 for l in sys.stdin:
  if l.startswith('SUMMARY'):
   assert int(l.split()[-1])==true==n;break
  hash0.update(l.encode());vv=list(map(int,l.split()[1:]));assert len(vv)==35 and sum(vv)==L;true+=1
  if bytes(v%3 for v in vv)in O:print(l.strip(),file=f);kept+=1;types[sum((max(0,-v)+1)//2 for v in vv)]+=1
 else:raise AssertionError('missing END')
 print('SUMMARY',k,L,e,'RESIDUE-RESTRICTED',key,'integralB',kept,file=f)
print('PASS all',true,'signed potentials weighted inverse audit; raw named orbit',key,'size',len(O),'restricted to',kept,'costs',types,'SHA',hash0.hexdigest(),flush=True)


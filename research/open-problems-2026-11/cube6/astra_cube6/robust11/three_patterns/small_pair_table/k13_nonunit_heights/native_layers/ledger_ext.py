"""Checked native outer ledger for any of heights 6..9, optional I (inside marked) / O / B2 tags when singleton excess is nonzero. Interrupted logs ignored."""
from pathlib import Path
from collections import defaultdict,Counter
import re,sys,json
p=Path(__file__).resolve().parent;X=p.parent/'k13m32';T=p.parent/'transport9/receipts';J=json.loads((X/'all.json').read_text());hm=int(sys.argv[1]);native=defaultdict(set);old=set();pos=0
for f in p.glob('*.log'):
 for l in f.read_text().splitlines():
  u=l.split()
  if len(u)<9 or u[0]!='COMPLETE' or not re.fullmatch(r'\d+-\d+',u[1])or u[3]!='P':continue
  i,n=map(int,u[1].split('-'));cf,a,b,c,e,P,tr,h,G,R,loss,s=J[i]
  if h!=hm:continue
  assert R[0]==0 and [int(u[4]),int(u[6])]==[P,tr]
  if u[2]=='YES':pos+=1;continue
  assert u[2]=='NO' and u[7]=='frames'and int(u[8])>0 and u[-2:]==['orientations','0'];native[i].add(n)
nat=set();phase=Counter();total=Counter();sets=defaultdict(list)
for i,q in enumerate(J):
 cf,a,b,c,e,P,tr,h,G,R,loss,s=q
 if h!=hm:continue
 phase0=int(bool(R[0]));total[phase0]+=1;orig=False
 for d in (X,T,p.parent/'boundary_link'/'receipts'):
  f=d/f'{i}.done'
  if not f.is_file():continue
  v=json.loads(f.read_text());H=v[5];z=v[6].split();assert v[:5]==[i,cf,R,s,loss] and H[:5]==[h,a+b+c,e,P,tr] and z[:7]==['COMPLETE',str(h),'range','0',str(H[-1]),'labels',str(H[-2])]and z[-3:]==['native','systems','zero']and len(v[7])==64;orig=True
 if orig:old.add(i)
 if i in native:
  assert not phase0;ex=set()
  for n in range(33):
   z0=32-a-b-c-n-e;y=7*13+len(s)-6*a-5*(b+c)-4*(n+e)-2*z0;z=z0-y
   if min(y,z)>=0 and 5*b+8*n+4*e+9*y+10*z==260+h+P and 10*c+4*n+12*e+12*y+20*z==455+tr:ex.add(n)
  assert native[i]<=ex and ex
  if native[i]==ex:nat.add(i)
 if orig or i in nat:phase[phase0]+=1
 else:sets[(phase0,len(s))].append(i)
print('h',hm,'mixed',phase[1],'/',total[1],'pure',phase[0],'/',total[0],'native-entire',len(nat),'receipts',len(old),'overlap',len(nat&old),'positive-lines',pos,'open distribution',[(x,len(y))for x,y in sorted(sets.items())])
if len(sys.argv)>2:
 for k,v in sorted(sets.items()):print(k,v)

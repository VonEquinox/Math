"""Reconstruct the complete partition at an actual pair multiplicity h, without trusting filenames or stdin ranges."""
from pathlib import Path
from itertools import product
from collections import defaultdict
import sys
p=Path(__file__).resolve().parent;h=int(sys.argv[1]);todo=[];catalog=defaultdict(int);Z=defaultdict(lambda:[0]*7)
for B in range(5,(25-2*h)//2+1):
 q=p/'zero_single_actual'/f'first-h{h}-b{B}';x=Path(str(q)+'.log');y=Path(str(q)+'-low.log');ok=False
 if x.exists() and y.exists() and y.stat().st_size and x.stat().st_size:
  a=x.read_text().splitlines()[-1];b=y.read_text().splitlines()[-1].split()
  if b[0]=='TOTAL':assert a.startswith(f'B {B} C {25-2*h-2*B} ')and a.endswith('surviving upper systems '+b[1])and b[-4:]==['0']*4;ok=True
 if not ok:todo.append(f'native-B{B}')
 else:print('native B',B,'upper',b[1])
for B in range(5):
 for a,w,c,e in product(range(6),range(8),range(5),range(7)):
  if 6*a+2*w+7*c+4*e!=27-h-B or 4*a+3*w+3*c+2*e>23:continue
  key=f'b{B}-a{a}w{w}c{c}e{e}';o=p/f'h{h}global';z=o/(key+'.in');q=o/(key+'-complete.log');catalog[w]+=1
  if not q.exists()or not q.stat().st_size:todo.append(key);continue
  with q.open('rb')as fi:
   fi.seek(max(fi.seek(0,2)-440,0));s=fi.read().decode().splitlines()[-1].split()
  if s[0]!='COMPLETE':todo.append(key);continue
  hh,nf,ne,bb,cc,lab,n=map(int,z.open().readline().split());assert(hh,nf,ne,bb,cc)==(h,a+w+c,e,B,25-2*h-2*B)
  assert s[:11]==['COMPLETE','h',str(h),'high32',str(nf),'high221',str(e),'selected','high','range','0'] and int(s[11])==n and s[-3:]==['native','systems','zero']
  rr=mass=0
  for l in q.open():
   if l.startswith('case '):
    v=l.split();assert v[:4]==['case',str(rr),'high','orbit']and 240%int(v[4])==0;rr+=1;mass+=int(v[4])
  assert (rr,mass)==(n,lab);t=[1,n,lab]+[int(s[s.index(k)+1])for k in('targets','matches','fourth','nodes')];Z[w]=[x+y for x,y in zip(Z[w],t)]
for w,size in sorted(catalog.items()):print('w',w,'/',size,'completed/reps/labelled/targets/high/fourth/nodes',*Z[w])
print('remaining',len(todo),todo)
if '--partial'not in sys.argv:
 assert not todo and all((p/n).read_text().startswith('PASS 36 planted')for n in('pair-boundary-general-controls.log','pair-boundary-unrestricted-controls.log'));print('PASS full actual multiplicity',h,'all native 27 systems excluded')

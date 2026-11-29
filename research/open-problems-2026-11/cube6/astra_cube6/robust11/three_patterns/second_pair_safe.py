from pathlib import Path
from itertools import product
import sys,subprocess
p=Path(__file__).resolve().parent;h=int(sys.argv[1]);o=p/f'second2-h{h}';o.mkdir(exist_ok=True)
def tail(q):
 if not q.exists()or not q.stat().st_size:return ''
 with q.open('rb')as f:f.seek(max(f.seek(0,2)-512,0));return f.read().decode().splitlines()[-1]
for B in range((25-2*h)//2,-1,-1):
 for a,w,c,e in product(range(6),range(8),range(5),range(7)):
  if 6*a+2*w+7*c+4*e!=27-h-B or 4*a+3*w+3*c+2*e>23 or 4*a+3*w>3*h:continue
  n=f'b{B}-a{a}w{w}c{c}e{e}';q=o/(n+'.in');hi=o/(n+'-high.log');z=o/(n+'-second.log')
  if not q.exists():
   with hi.open('w')as g:subprocess.run([str(p/'pair_guard_second_high'),*map(str,(h,a,w,c,e,B)),str(q)],check=True,stdout=g)
  hh,nf,ne,bb,cc,lab,r=map(int,q.open().readline().split());assert(hh,nf,ne,bb,cc)==(h,a+w+c,e,B,25-2*h-2*B)
  an=p/f'guard-h{h}'/(n+'.in')
  if an.exists():v=list(map(int,an.open().readline().split()));assert v[-2:]==[lab,r],(n,v,lab,r)
  if not tail(z).startswith('COMPLETE '):
   with z.open('w')as g:subprocess.run([str(p/'pair_guard_second_low_v2'),str(q),'0',str(r)],check=True,stdout=g)
  l=tail(z).split();assert l[:12]==['COMPLETE','h',str(h),'high32',str(nf),'high221',str(e),'selected','high','range','0',str(r)]and l[-3:]==['native','systems','zero'];W=0;N=0
  for line in z.open():
   if line.startswith('case '):v=line.split();assert v[:4]==['case',str(N),'high','orbit'];N+=1;W+=int(v[4])
  assert (N,W)==(r,lab);print(n,lab,r,'independent generic low nodes',l[l.index('nodes')+1],flush=True)
print('PASS all integral B, all actual high physical frames, independent native incidence orientation at actual h',h,flush=True)

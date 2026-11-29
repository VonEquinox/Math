"""Independent full-case ledger: each pair sum B either covered by completed native uncompressed proof or every high shape truly covered. No reliance on saved partial bookkeeping lists."""
from pathlib import Path
from itertools import product
from collections import Counter,defaultdict
import subprocess,sys
p=Path(__file__).resolve().parent;h=int(sys.argv[1]);S=Counter();todo=[];weights=defaultdict(lambda:[0]*7)
subprocess.run([sys.executable,'-B',str(p/'check_gamma_guard.py')],stdout=subprocess.DEVNULL,check=True)
def tail(q):
 if not q.exists()or not q.stat().st_size:return ''
 with q.open('rb')as f:f.seek(max(f.seek(0,2)-512,0));return f.read().decode().splitlines()[-1]
for B in range((25-2*h)//2+1):
 C=25-2*h-2*B;native=p/'zero_single_actual'/f'first-h{h}-b{B}';a=tail(Path(str(native)+'.log'));z=tail(Path(str(native)+'-low.log')).split()
 if a.startswith(f'B {B} C {C} ')and z and z[0]=='TOTAL':
  assert a.endswith('surviving upper systems '+z[1])and z[-4:]==['0']*4;S['entire_B_by_original_native']+=1;print('B',B,'native upper, lower recursion',z[1:3]);continue
 by=Counter()
 for a,w,c,e in product(range(6),range(8),range(5),range(7)):
  if 6*a+2*w+7*c+4*e!=27-h-B or 4*a+3*w+3*c+2*e>23:continue
  n=f'b{B}-a{a}w{w}c{c}e{e}'
  if 4*a+3*w>3*h:by['analytic']+=1;continue
  for folder,kind in ((f'h{h}global','unconditionally-ungated'),(f'guard-h{h}','gamma-gated')):
   o=p/folder;q=o/(n+'-complete.log');t=tail(q).split()
   if not t or t[0]!='COMPLETE':continue
   z=o/(n+'.in');hh,nf,ne,bb,cc,lab,num=map(int,z.open().readline().split());assert [hh,nf,ne,bb,cc]==[h,a+w+c,e,B,C]
   assert t[:12]==['COMPLETE','h',str(h),'high32',str(nf),'high221',str(e),'selected','high','range','0',str(num)]and t[-3:]==['native','systems','zero']
   rr=wt=0
   for l in q.open():
    if l.startswith('case '):
     k=l.split();assert k[:4]==['case',str(rr),'high','orbit']and 240%int(k[4])==0;rr+=1;wt+=int(k[4])
   assert (rr,wt)==(num,lab);by[kind]+=1;v=[1,rr,wt]+[int(t[t.index(k)+1])for k in('targets','matches','fourth','nodes')];weights[kind]=[x+y for x,y in zip(weights[kind],v)];break
  else:todo.append(n);by['open']+=1
 S.update(by);print('B',B,by)
print('whole native or shape totals',S);print('shapes/high reps/labelled/marked/high matches/full fourth/DFS',dict(weights));print('open',len(todo),todo)
if '--partial' not in sys.argv:
 assert not todo and all((p/n).read_text().startswith('PASS 36 planted')for n in ['pair-boundary-general-controls.log','pair-boundary-unrestricted-controls.log']);print('PASS all actual h',h,'unrestricted 27 systems excluded')

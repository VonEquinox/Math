"""Live partial and strict frozen audit; independent enumeration of every potential high type. A missing COMPLETE is never counted."""
from pathlib import Path
from itertools import product
import sys,subprocess,collections
p=Path(__file__).resolve().parent;total=collections.defaultdict(lambda:[0]*7);left=[];mset=collections.Counter()
for z in (p/'pair-boundary-general-controls.log',p/'pair-boundary-unrestricted-controls.log'):assert z.read_text().startswith('PASS 36 planted')
for B in range(3,8):
 q=p/'zero_single_actual'/f'first-h5-b{B}';a=Path(str(q)+'.log').read_text().splitlines()[-1];b=Path(str(q)+'-low.log').read_text().splitlines()[-1].split();assert a.startswith(f'B {B} C {15-2*B} ')and a.endswith('surviving upper systems '+b[1])and b[0]=='TOTAL'and b[-4:]==['0']*4
for B in range(3):
 for a,w,c,e in product(range(6),range(8),range(5),range(7)):
  if 6*a+2*w+7*c+4*e!=22-B or 4*a+3*w+3*c+2*e>23:continue
  n=f'b{B}-a{a}'+(f'w{w}' if w else '')+f'c{c}e{e}';o=p/('h5slots'if w>=3 else'h5boundary');inp=o/(n+'.in');v0=list(map(int,inp.open().readline().split()));assert v0[:5]==[5,a+w+c,e,B,15-2*B];lab,reps=v0[-2:];mset[B,w]+=1;closed=False
  for fl in (o/(n+'-merged.log'),o/(n+'-complete.log'),o/(n+'-alternative.log')):
   if not fl.exists()or not fl.stat().st_size:continue
   with fl.open('rb')as f:
    f.seek(max(f.seek(0,2)-440,0));ss=f.read().decode().splitlines()[-1]
   if not ss.startswith('COMPLETE '):continue
   v=ss.split();
   if int(v[11]) !=reps:continue
   assert v[:11]==['COMPLETE','h','5','high32',str(a+w+c),'high221',str(e),'selected','high','range','0']and int(v[11])==reps and v[-3:]==['native','systems','zero']
   rr=mass=0
   for l in fl.open():
    if l.startswith('case '):
     s=l.split();assert int(s[1])==rr and s[2:4]==['high','orbit']and 240%int(s[4])==0;rr+=1;mass+=int(s[4])
   assert rr==reps and mass==lab;st=[1,rr,lab]+[int(v[v.index(k)+1])for k in('targets','matches','fourth','nodes')];total[B,w]=[x+y for x,y in zip(total[B,w],st)];closed=True;break
  if not closed:left.append(n)
for bw,size in sorted(mset.items()):print('B,w41',*bw,'complete',total[bw][0],'/',size,'high reps/labelled, targets, positive-bound 221 placements, full lower candidates, exact DFS nodes',*total[bw][1:])
print('remaining',left)
if '--partial'not in sys.argv:assert not left;print('PASS whole free pair-hole branch h=5 has no native 27-sheet solution.')

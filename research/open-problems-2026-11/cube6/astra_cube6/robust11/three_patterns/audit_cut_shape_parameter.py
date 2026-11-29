"""Independent ledger checker: rebuild exact integer seven-type catalogue; check every profile, stabilizer mass, completion trailer, positive controls."""
from pathlib import Path
from itertools import product
from collections import defaultdict
import sys
p=Path(__file__).resolve().parent;g=int(sys.argv[1]);o=p/f'g{g}boundary';out=defaultdict(lambda:[0]*7);todo=[]
for h in(2,3,4,5):
 for a,b,c,d,e in product(range(6),range(8),range(8),range(12),range(12)):
  f=23-4*a-3*b-3*c-2*d-2*e;B=27-h-6*a-2*b-7*c-4*e;C=25-2*h-2*B
  if min(f,B,C)<0 or 27-(a+b+c+d+e+f)!=g:continue
  nm=f'h{h}-{a}{b}{c}{d}{e}';z=o/(nm+'.in');q=o/(nm+'-complete.log')
  if not q.exists()or not q.read_text().splitlines()or not q.read_text().splitlines()[-1].startswith('COMPLETE '):
   todo.append(nm);continue
  hh,nf,ne,B2,C2,lab,n=map(int,z.open().readline().split());assert(hh,nf,ne,B2,C2)==(h,a+b+c,e,B,C)
  L=q.read_text().splitlines();assert len(L)==n+1;weight=0
  for i,l in enumerate(L[:-1]):
   s=l.split();assert s[:4]==['case',str(i),'high','orbit']and 240%int(s[4])==0;weight+=int(s[4])
  assert weight==lab;v=L[-1].split();assert v[:11]==['COMPLETE','h',str(h),'high32',str(nf),'high221',str(e),'selected','high','range','0']and int(v[11])==n and v[-3:]==['native','systems','zero']
  z=[1,n]+[int(v[v.index(k)+1])for k in('reps','targets','matches','fourth','nodes')];out[h]=[x+y for x,y in zip(out[h],z)]
for h,v in out.items():print('h',h,'type cases, high orbits, pair reps, exact marked triangles, high placements, fourth, orientation nodes',v)
print('uncompleted',todo)
if '--partial'not in sys.argv:assert not todo;assert (p/'pair-boundary-general-controls.log').read_text().startswith('PASS 36 planted');print('PASS all four hole multiplicities complete at total cut count',g)

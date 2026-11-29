from itertools import product
from pathlib import Path
import ast
p=Path(__file__).resolve().parent;T=[(0,5,7),(1,3,8),(2,1,9),(0,4,11),(1,2,12)]
for h in range(2,6):
 R=set()
 for a,b,c,d,e in product(range(6),range(8),range(8),range(12),range(12)):
  f=23-4*a-3*b-3*c-2*d-2*e;g=27-sum((a,b,c,d,e,f));B=27-h-6*a-2*b-7*c-4*e;C=25-2*h-2*B
  if min(f,B,C)>=0 and g==9:R.add((c,e,B+h));assert a==b==0
 assert R==set(T);sumt=sump=ne=0
 for z,(c,e,K)in enumerate(T):
  f=p/f'boundary-h{h}-c{c}e{e}';num=sum(bool(l)for l in Path(str(f)+'.txt').read_text().splitlines())
  if z>=3:assert num==0;continue
  hi=Path(str(f)+'.in').read_text().splitlines()[0].split();assert list(map(int,hi[:6]))==[h,c,e,K-h,25-2*K,num];n=int(hi[-1]);L=Path(str(f)+'.log').read_text().splitlines();assert len(L)==n+1
  for i,l in enumerate(L[:-1]):assert l.startswith(f'case {i} high orbit ')and l.endswith('nonnegative full fourth 0')
  t=L[-1].split();assert t[:11]==['COMPLETE','h',str(h),'high32',str(c),'high221',str(e),'selected','high','range','0']and int(t[11])==n and t[-3:]==['native','systems','zero']and t[t.index('matches')+1]=='0';sumt+=int(t[t.index('targets')+1]);sump+=int(t[t.index('reps')+1]);ne+=n
 print('actual hole',h,'high orbit classes',ne,'pair representatives',sump,'complete triangle multisets after integral degree and binary boundary',sumt,'ternary orientation candidates 0')
ctrl=(p/'pair-boundary-controls.log').read_text();assert '90 raw planted'in ctrl and '20 planted 221'in ctrl
print('PASS 9 total cuts impossible for h=2..5. Together with six-coordinate count and the 20-cut native replay, 10<=total cuts<=19.')

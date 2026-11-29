'''Cross-check named exhaustive CSP outcomes vs all condensed positive-circuit classes and raw multiplicities. OPEN is unresolved; FOUND fails exclusion.'''
from pathlib import Path
from collections import Counter
import sys
here=Path(__file__).parent
for n in (30,32):
 lim=n+(int(sys.argv[2] if n==32 and len(sys.argv)>2 else sys.argv[1])if len(sys.argv)>1 else 2);raw=Path(f'/tmp/ico_degen{n}_unique.list');input_classes={q.split()[0]:(int(q.split()[1]),int(q.split()[0].split('_')[-1]))for q in raw.read_text().splitlines()if int(q.split()[1])<=lim};state={a:[]for a in input_classes};files=[here/f'gale_degen{n}run.log',here/f'gale_retry{n}d2.log',here/f'gale_cyclic{n}d3.log',here/f'gale_quota{n}d3.log',here/f'gale_tail{n}d3.log'];
 files+=[here/f'gale_all{n+4}_{n}.log',here/f'gale_all{n+5}_{n}.log'];
 if n==32:files+=list(here.glob('ico_last35_*.log'))
 for f in files:
  if not f.is_file():continue
  for l in f.read_text().splitlines():
   q=l.split()
   if len(q)<7 or q[0]not in state:continue
   assert q[1]=='n,circuits'and int(q[2])==n and int(q[3])==input_classes[q[0]][0]
   if q[-1]in('NONE','FOUND','OPEN'):state[q[0]].append(q[-1]);
 cnt=Counter();cov=Counter();
 for nm,(N,mult)in input_classes.items():
  assert 'FOUND'not in state[nm];done='NONE'in state[nm];cnt[N,done]+=1;cov[N,done]+=mult
 print('target',n,'circuit cap',lim,'N -> (#exactly excluded, raw multiplicity, #still open):',[(N,cnt[N,True],cov[N,True],cnt[N,False])for N in range(n,lim+1)],flush=True)
 if any(not t and v for (N,t),v in cnt.items()):sys.exit(1)
for n in(30,32):
 f=here/f'gale_explicit{n}d1.log';L=f.read_text().splitlines();assert len(L)==(1899 if n==30 else 1998)and all(l.endswith(' NONE')for l in L);print('independent omissions <=1 done',n,len(L))

"""Reconcile all p-specific signed questions: reject conclusions based only on partially traversed graphs or capped queries. First run audit_shadow_cover.py for the independent orbit-mass audit."""
from pathlib import Path
from collections import Counter,defaultdict
from sys import argv
import json
p=int(argv[1]);base='p16-shadow-full'if p==16 else'p15-shadow-rest';raw=lambda f:[list(map(int,l.split()))for l in Path(f).read_text().splitlines()];allq={z[0]:z for z in raw(f'p{p}global.in')};needed={z[0]:z for z in raw(f'p{p}-necessary.in')};whole=raw(base+'.in');n=whole[7][0];assert whole[0]==[6] and len(whole)-8==n;rows=whole[8:];kproj=lambda z:(*z[1:5],*z[-7:-4],z[-3]);upper={z[0]:z for z in raw('p14-hard-up.in')};keep=set(needed)if p==16 else{i for i,v in json.loads(Path('p15-shadow-select.json').read_text()).items()if v==['not-yet']};keep=set(map(int,keep));phys={};bad=Counter();allPhys=Counter(v[1]for v in rows);assert set(allPhys)==keep
for name in argv[2:]:
 if not Path(name).exists():continue
 for l in Path(name).read_text().splitlines():
  a=l.split()
  if not a or not a[0].isdigit():continue
  assert a[-2:]==['status','EXHAUSTED'];i=int(a[0]);v=rows[i];g,q,m=v[:3];u,w=v[3+m:5+m];assert tuple(map(int,(a[2],a[4],a[6],a[7])))==(g,q,u,w);phys[i]=name
free={};fix={};fu=['p14-hard-free.log','p14-b1-free.log','p14-extra-hard.log','p14-last-hard.log','free-b8-ls.log','free-edge-control.log','free-p15-end.log','free-frechet-53.log'];fx=[f'p{p}-soft-bal.log',f'p{p}-tail-bal.log',f'p{p}-slice1.log'];
for f in fu:
 if Path(f).exists():
  for l in Path(f).read_text().splitlines():
   a=l.split()
   if a[:1]==['KEY']and a[-2:]==['sat','0']:free[kproj(upper[int(a[1])])]=f
for f in fx:
 if Path(f).exists():
  for l in Path(f).read_text().splitlines():
   a=l.split()
   if a[:1]==['QUERY']and a[-2:]==['SAT','0']:fix[int(a[1])]=f
cnt=Counter();remain=Counter();remainG=Counter();liveq=[];checkSS=Path('all-positive-single-low.log').read_text().splitlines()[-1]=='TOTAL 3103 4387 0 0 0 0';assert checkSS
for i,z in allq.items():
 if z[4]:cnt['no positive singleton']+=1;continue
 if z[2]in(7,14)and z[3]in(0,5):cnt['mixed budget 0/5 excluded']+=1;continue
 assert i in needed
 if i in fix:cnt['native fixed spectra']+=1;continue
 if kproj(z)in free:cnt['unrestricted noncut-low spectra']+=1;continue
 assert i in keep,(i,z);miss=[j for j,v in enumerate(rows)if v[1]==i and j not in phys]
 if not miss:cnt['all genuine cut graphs by intersection shadows']+=1
 else:
  cnt['unfinished signed types']+=1;liveq.append(i);remain[i]+=len(miss)
  for j in miss:remainG[rows[j][0]]+=1
print('p',p,'complete original signed families',len(allq),'resolution',dict(cnt));print('all genuine fixed graph/mark rows',len(rows),'literal visited',len(phys),'uncovered even including global spectral certificates',sum(remain.values()),'unclosed graph classes',len(remainG),'of',41 if p==15 else 21,'still signed',liveq);print('open by graph',dict(sorted(remainG.items())));print('open by signed type',dict(sorted(remain.items())));

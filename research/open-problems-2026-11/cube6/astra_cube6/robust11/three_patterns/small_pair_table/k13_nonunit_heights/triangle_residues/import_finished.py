"""Integrate only complete, unpinned searches over full normalized color catalogue. Construction probes and limited/pinned controls are explicitly excluded."""
from pathlib import Path
import json,re
p=Path(__file__).resolve().parent;n=p.parent/'native_layers';j=json.loads((p.parent/'k13m32/all.json').read_text());ctl=(p/'recovery-controls.log').read_text();assert 'PASS reverse recovered real witness' in ctl and 'agreement of two raw ternary catalogue engines' in ctl;terms={}
for engine,src,cap,sch in [('reverse','reverse15-uncounted.log',15,'small15.jobs'),('joint','joint15-free.log',15,'small15.jobs'),('joint','target7-free.log',15,'target7.jobs'),('joint','restart-free.log',21,'restart-all21.jobs'),('degrees','degrees-target7-free.log',15,'target7.jobs'),('degrees','degrees-wide-free.log',0,'degrees-wide.jobs'),('qlut','qpriority-free.log',0,'qpriority.jobs'),('revzero','revzero-free.log',0,'revzero-all.jobs'),('rjzero','rjzero-target-free.log',0,'rjzero-target.jobs'),('pricezero','pzero-free.log',0,'pzero-all.jobs'),('flip','flip-target-free.log',0,'flip-target.jobs'),('joint','joint18-free.log',18,'small18.jobs'),('joint','mixed-paces.log',21,'small21.jobs')]:
 if engine in('revzero','rjzero','pricezero','flip'):
  assert f'PASS {engine} recovered real witness' in (p/f'{engine}-controls.log').read_text()
  if engine!='revzero':assert '13 complete distance layers' in (p/'quotient-complete-cold-check.log').read_text()
 if engine=='qlut':assert 'PASS qlut recovered real witness' in (p/'qlut-controls.log').read_text() and '13 complete distance layers' in (p/'quotient-complete-cold-check.log').read_text()
 if engine=='degrees':assert 'PASS degrees recovered real witness' in (p/'degrees-controls.log').read_text()
 f=p/src
 if not f.exists()or engine=='joint'and 'PASS joint recovered real witness' not in ctl:continue
 jj={z.split()[0]:list(map(int,z.split()[1:]))for z in(p/sch).read_text().splitlines()}
 for l in f.read_text().splitlines():
  u=l.split()
  if len(u)<10 or u[:1]!=['COMPLETE']or not re.fullmatch(r'[0-9]+-[0-9]+',u[1])or u[2:4]!=['NO','P']or u[-2:]!=['orientations','0']:continue
  v,q=map(int,u[1].split('-'));_,a,b,c,e,P,T,h,G,R,L,ss=j[v];k,hh,aa,bb,cc,dd,ee,yy,zz=jj[u[1]];cap0=cap or(21 if T+e+q<=21 else 27);rr=(p/f'native1-cap{cap0}.log').read_text().splitlines();assert rr[-1].startswith(f'SUMMARY 7 k 1 cap {cap0} ');assert (k,h,hh,aa,bb,cc,dd,ee)==(13,8,8,a,b,c,q,e) and (int(u[4]),int(u[6]))==(P,T)and yy>=0 and not R[0]and not ss and T+e+q<=cap0 and u[7]=='frames'and int(u[8])>=1
  terms[u[1]]=l
(n/'h8-certificate-residue-roots.log').write_text('\n'.join(l for _,l in sorted(terms.items()))+'\n');print('accepted complete original 7-point joint root branches',len(terms))

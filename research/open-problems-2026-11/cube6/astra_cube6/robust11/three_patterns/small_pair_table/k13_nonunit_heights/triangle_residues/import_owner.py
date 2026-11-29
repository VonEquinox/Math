"""Independently verify branch parameters, entire uncapped source-root count at its exact price, and true positive controls."""
from pathlib import Path
import math,re,json,collections
p=Path(__file__).resolve().parent;j=json.loads((p.parent/'k13m32/all.json').read_text());outs={}
for mode,job,log in [('reverseowner','bigb-smallD.jobs','bigb-free.log')]:
 ctr=(p/f'{mode}-controls.log').read_text();assert 'PASS reverseowner recovered real witness 64 decks 20 20'in ctr and 'PASS reverseowner recovered real witness 1 decks 6 2'in ctr
 catalog=collections.Counter(int(l.split()[1])for l in(p/'native1-cap27.log').read_text().splitlines()if l.startswith('leaf '));catalog21=collections.Counter(int(l.split()[1])for l in(p/'native1-cap21.log').read_text().splitlines()if l.startswith('leaf '));assert catalog21=={m:n for m,n in catalog.items()if m<=21};rows={a.split()[0]:list(map(int,a.split()[1:]))for a in(p/job).read_text().splitlines()}
 for l in(p/log).read_text().splitlines():
  a=l.split()
  if len(a)<12 or a[0]!='COMPLETE'or a[2]!='NO':continue
  i,d=map(int,a[1].split('-'));_,aa,bb,cc,ee,P,T,h,GG,R,loss,s=j[i]
  k,hh,a0,b,c,d0,e,y,z=rows[a[1]];assert (k,hh,aa,bb,cc,d,ee)==(13,8,a0,b,c,d0,e)and h==hh and not s and not R[0] and a0+b+c+d+e+y+z==32
  W=T+d+e;assert a[3:8]==['P',str(P),'T',str(T),'frames'] and W<=27 and a[-2:]==['orientations','0']and int(a[8])==1+sum(cnt for m,cnt in catalog.items()if m<=W and (W-m)%3==0)
  assert 'reverse-degree-graphs'in a and 'price-lifts'in a;outs[a[1]]=l
out=p.parent/'native_layers/h8-physical-owner-first.log';out.write_text(''.join(l+'\n'for _,l in sorted(outs.items())));print('PASS full raw-ternary catalogue and positive physical controls; completed native degree-meet suites',*sorted(outs))

"""Expand each genuinely labelled positive excess and original-unit exception (ID>=64) into a native 64-integer target for all remaining double rows."""
from pathlib import Path
from ast import literal_eval
from collections import Counter
import sys,gzip,subprocess
p=Path(__file__).resolve().parent;R={a[0]:(a[1],a[2]) for l in(p/'cut-mixed-unit-source.txt').read_text().splitlines()if(a:=literal_eval(l))};F=(1,(1,0,1,0,0,0,0));V=[s for s in range(64)if s not in(0,3)]
def mask(r):
 d,c=r;return [int(sum(c[i]for i in range(6)if s>>i&1)==d)for s in range(64)]
mod={i:mask(r)for i,r in R.items()};fc=mask(F)
for fld in sys.argv[1:]:
 pref=p/fld;Q=[literal_eval(l)for l in Path(str(pref)+'-targets.txt').read_text().splitlines()];N=[mask(t)for t in Q];P0=Path(str(pref)+'-surv.gz');S=gzip.open(P0,'rt')if P0.exists()else Path(str(pref)+'-surv.txt').open();meta=[];stats=Counter();cmax=0
 with Path(str(pref)+'-native.in').open('w')as o:
  for t,l in enumerate(S):
   q,tok,*cs=l.split();g=int(q);Sx=list(map(int,cs));E=[s for s in Sx if s<64];W=[s for s in Sx if s>=64];Y=[0]*64;tt=25-len(W)
   for s in V:Y[s]=11-fc[s]-N[g][s]-sum(mod[i][s]for i in W)
   for s in E:Y[s]+=1
   a6=[sum((-1)**((s&(127^(1<<i))).bit_count())*Y[s]for s in V)for i in range(7)];tot=-sum(a6)
   for a in range(tt+1):
    bb=tot-35*a
    if bb<0 or bb%20 or bb//20>tt-a:continue
    if any((x+5*a)%10 or not 0<=x+5*a<=10*a for x in a6[:2])or any((-x-5*a)%10 or -x-5*a<0 for x in a6[2:]):continue
    cmax=max(cmax,bb//20)
   print(t,g,tt,*Y,file=o);stats[g]+=1;meta.append((g,W,E))
 Path(str(pref)+'-native-meta.txt').write_text('\n'.join(map(str,meta))+'\n');print(fld,'targets',sum(stats.values()),'populated fixed orbits',len(stats),'max sixth-possible N221',cmax,flush=True)
 if cmax<=6:
  with Path(str(pref)+'-upper.log').open('w')as out:subprocess.run([str(p/'pair_double_upper'),str(pref)+'-native.in',str(pref)+'-orient.in'],check=True,stdout=out)

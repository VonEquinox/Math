"""Fast local genuine 6D optimal 16-sheet six-covers. Export one per distinct geometric incidence profile, hence guaranteed S7 inequivalent (not a completeness statement)."""
from pathlib import Path
from itertools import combinations_with_replacement
from collections import Counter
import json,random,sys
p=Path(__file__).resolve().parent;q=json.loads(Path(sys.argv[1]).read_text());C=[tuple(1-z.count(i)for i in range(7))for z in combinations_with_replacement(range(7),5)];idx={c:i for i,c in enumerate(C)}
W=[sum(1<<s for s in range(1,64) if sum(c[i]for i in range(6)if s>>i&1)==1)for c in C];base=tuple(sorted(idx[tuple(1-int(e)for e in z)]for z,u in q.items()for _ in range(u)));Q=[base];seen={base};S={};g=random.Random(612348);layer=[[v for v in range(1,64)if min(v.bit_count(),7-v.bit_count())==j]for j in (1,2,3)];at=0
while at<len(Q)and at<700:
 r=g.randrange(at,len(Q));Q[at],Q[r]=Q[r],Q[at];d=Q[at];v=[sum(W[i]>>j&1 for i in d)for j in range(64)];assert min(v[1:])>=6 and len(d)==16;e=sum(1<<j for j in range(1,64)if v[j]==6);key=tuple(tuple(sorted(v[i]for i in a))for a in layer);S.setdefault(key,d);at+=1
 for j,i in enumerate(d):
  if j and i==d[j-1]:continue
  t=W[i]&e
  for b,m in enumerate(W):
   if t&~m or i==b:continue
   nn=tuple(sorted(d[:j]+(b,)+d[j+1:])); 
   if nn not in seen:seen.add(nn);Q.append(nn)
if len(S)==1 and len(Q)==1:
 print('no one-exchange; enumerate two-exchange templates')
 d=base;v=[sum(W[i]>>j&1 for i in d)for j in range(64)];T=sum(1<<j for j in range(1,64)if v[j]==6);U=sum(1<<j for j in range(1,64)if v[j]==7)
 for i in range(16):
  for j in range(i):
   x,y=W[d[i]],W[d[j]];b=(x&y)&T;a=(x|y)&T|(x&y&U);good=[z for z,u in enumerate(W)if not b&~u]
   for ii,z in enumerate(good):
    for o in good[ii:]:
     if a&~(W[z]|W[o]):continue
     nn=list(d);nn[i]=z;nn[j]=o;nn=tuple(sorted(nn))
     v=[sum(W[id]>>s&1 for id in nn)for s in range(64)];assert min(v[1:])>=6
     key=tuple(tuple(sorted(v[s]for s in a))for a in layer);S.setdefault(key,nn)
out=[[(1,C[i])for i in d]for d in S.values()];(p/'six6_16_inequiv.json').write_text(json.dumps(out,separators=(',',':')));print('6D sixfold 16 true unit sheets, inequivalent by S7-invariant layer histogram',len(S),'explored',at,'seen',len(seen))

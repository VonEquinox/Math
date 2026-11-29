from pathlib import Path
from itertools import permutations,combinations
from collections import Counter
import numpy as np,subprocess
p=Path(__file__).resolve().parent;V=[v for v in range(1,128)if v.bit_count()<=3];I={v:i for i,v in enumerate(V)};E=list(combinations(range(7),2));H=np.fromfile('nonedge.bin','<u8');raw=(p/'g914.dat').read_text().splitlines(True);body=''.join(raw[2:]);GS={int(z[0]):(int(z[1]),list(map(int,z[5:])))for l in open('six10.graphs')if (z:=l.split())};seed=[list(map(int,l.split()))for l in open('../../../.research-runs-q10/freegood1')]
for G in (914,920,808):
 m,D=GS[G];perm={}
 for q in permutations(range(7)):
  x=sum(1<<E.index(tuple(sorted((q[u],q[v]))))for i,(u,v)in enumerate(E)if m>>i&1)
  if x not in perm:perm[x]=[q.index(i)for i in range(7)]
 masks=set()
 for _,_,x,*js in seed:
  if x not in perm:continue
  pn=perm[x];im=[I[sum(1<<pn[i]for i in range(7)if v>>i&1)]for v in V];hz=[sum(1<<im[i]for i in range(63)if int(H[j])>>i&1)for j in js];bad=tuple(i for i in range(63) if sum(h>>i&1 for h in hz)<D[i]);assert len(bad)==1 and sum(h>>bad[0]&1 for h in hz)==D[bad[0]]-1;masks.add(bad[0])
 if G==914:assert masks
 for k in sorted(masks)[:2]:
  dn=D.copy();dn[k]-=1;fn=p/f'c{G}-{k}.dat';o=[6,3,2,0,1,4,5];fn.write_text(' '.join(map(str,[G,15,10,1946,*o]))+'\n'+' '.join(map(str,dn))+'\n'+body)
  r=subprocess.run([p/'chain2',fn,'6','30000000','-'],capture_output=True,text=True,check=True);(p/f'c{G}-{k}.log').write_text(r.stdout);assert 'WITNESS'in r.stdout;ids=list(map(int,r.stdout.split('WITNESS')[-1].split()));assert len(ids)==10 and all(sum(int(H[j])>>i&1 for j in ids)>=dn[i]for i in range(63));print('PASS genuine relaxed target',G,'point mask',V[k],'full 63-row independent verification',flush=True)

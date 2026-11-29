from pathlib import Path
import json,sys
p=Path(__file__).resolve().parent;A=json.loads((p/'k16m39/all.json').read_text());Z=[tuple(map(int,l.split()))for l in(p/'eligible_rows.dat').read_text().splitlines()];H=[int(x)for x in sys.argv[1:]];out=set()
for h in H:
 fn=p/f'one-real-h{h}-types.log';lines=fn.read_text().splitlines();assert lines[-1].startswith(f'ALL fixed single real h={h}');R=set()
 for l in lines:
  if not l.startswith('TYPE '):continue
  _,i,P,T,a,b,c,e=l.split();L,d,*C=Z[int(i)-1];v=[int(j)for j in(a,b,c,e,P,T)];ix=[j for j,z in enumerate(A)if z[1:7]==v and z[7]==h and z[9]==[d,C]and z[10]==L and not z[11]];assert len(ix)==1;R.update(ix)
 out|=R
 print(h,'fully regenerated original jobs',sum(q[7]==h and bool(q[9][0])for q in A),'mod-compatible original jobs',len(R),'uncertified',sum(not(p/f'k16m39/{j}.done').exists()for j in R))
(p/('keep-'+''.join(map(str,H))+'.lst')).write_text(' '.join(map(str,sorted(out)))+'\n')

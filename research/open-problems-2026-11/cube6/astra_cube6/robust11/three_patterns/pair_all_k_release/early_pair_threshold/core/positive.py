from pathlib import Path
from itertools import combinations_with_replacement as cw
from collections import defaultdict
from random import Random
import subprocess,sys,json
p=Path(__file__).resolve().parent;base=p.parent;k,r=map(int,sys.argv[1:]);import os;os.environ.update(TARGET_K=str(k),TARGET_M=str(r));base=p;o=p/f'controls{k}m{r}';o.mkdir(exist_ok=True);R=Random(113302);V=[s for s in range(128)if 1<=s.bit_count()<=3];real=[(1,(-1,0,0,0,1,1,1)),(2,(1,1,1,1,0,0,0))];F=defaultdict(list)
for u in cw(range(7),5):
 b=tuple(u.count(j)for j in range(7));shape=tuple(sorted((x for x in b if x),reverse=True));F[shape].append(tuple(1-x for x in b))
def cov(c,d,s):return int(sum(c[i]for i in range(7)if s>>i&1)==d)
for v in range(18):
 g=o/f'{v}.dat';num=v%3;fixed=[(d,tuple(R.sample(c,len(c))))for d,c in real[:num]];sel=[R.choice(F[((5,),(4,1),(3,2))[v%3]])] + [R.choice(F[(2,2,1)])for _ in range(v%4)]+[R.choice(F[(3,1,1)])for _ in range(v%2)]+[R.choice(F[(2,1,1,1)])for _ in range(4)];sel.extend(R.choice(F[(1,1,1,1,1)])for _ in range(r-num-len(sel)));total={s:sum(cov(c,1,s)for c in sel)+sum(cov(c,d,s)for d,c in fixed)for s in range(128)};h=total[3]
 P=R.choices([s for s in V if s.bit_count()==2 and s!=3],k=v%3);T=R.choices([s for s in V if s.bit_count()==3],k=2+v%3);B=len(P);C=len(T);dd=k-h
 delta={s:sum(cov(c,1,s)for c in sel)-(h if s==3 else k)-P.count(s)-T.count(s)for s in V};beta=[sum(z*(1-2*((s&q).bit_count()%2))for s,z in delta.items())for q in range(128)];vv=[sum(cov(c,d,s)for d,c in fixed)for s in range(128)];im=sum(vv[s]for s in V) # not used by the code after configuration has been supplied
 g.write_text(' '.join(map(str,[h,num,0,2*B+C,7*k-2*r,r,9,100,1]+beta+vv+list(range(7))))+'\n');rr=o/f'{v}.ref';rr.write_text(' '.join(map(str,(total[s]for s in range(128))))+'\n');a,w,c=(int(v%3==j)for j in range(3));out=o/f'{v}.in';jobs=o/f'{v}.high';jobs.write_text(f'{g} {a} {w} {c} {v%4} {B} {out}\n');subprocess.run([str(base/'bin/high'),str(jobs)],stdout=subprocess.DEVNULL,check=True)
 lo=o/f'{v}.proof';lj=o/f'{v}.low';lj.write_text(f'{g} {out} {lo}\n');run=subprocess.run([str(base/'bin/low'),str(lj),str(rr)],stdout=subprocess.DEVNULL);assert run.returncode==7 and 'original ids'in lo.read_text().splitlines()[-1],(v,run.returncode,lo.read_text().splitlines()[-3:]);print('planted',v,'raw high rows',out.open().readline().strip(),'64 point signature recovered',flush=True)
print('PASS 18 full native signed-offset positive controls, with 0–2 fixed rational planes, all high-mark types and repetitions. All restored on original vertices.')

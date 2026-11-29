"""Predict a good reveal ordering for the complete native integer tree. Prefix-only runs are NEVER used as UNSAT certificates."""
from pathlib import Path
import os,itertools,re,subprocess,sys,random
def run(src,exe,i):
 src=Path(src);f=src/f's{i}';base=f.read_text().splitlines();of=src/f'trial-order-{i}';rng=random.Random(9171+int(i));allord=['56743210','05673412','07651423','57463012','17456320','07513462','50263741','75016423'];perm=list(range(8))
 for j in range(45):rng.shuffle(perm);allord.append(''.join(map(str,perm)))
 rr=[]
 for no,order in enumerate(allord):
  buf=base.copy();buf[1]=' '.join(order);of.write_text('\n'.join(buf)+'\n');r=subprocess.check_output([str(exe),str(of),'2000000','7000000'],env={**os.environ,'SEVEN_CHAIN_STOP':'3'},text=True);level=list(map(lambda z:tuple(map(int,z.split('/'))),r.split(' levels')[1].split()));assert 'PREFIX-ONLY'in r
  if 'OPEN'not in r:rr.append((level[3][1],level[3][0],order))
  if no%8==7:print(i,no,sorted(rr)[:3],flush=True)
 rr.sort();print(i,'best',rr[:6],flush=True);best=rr[0][-1];base[1]=' '.join(best);(src/f'best{i}').write_text('\n'.join(base)+'\n')
if __name__=='__main__':run(*sys.argv[1:])

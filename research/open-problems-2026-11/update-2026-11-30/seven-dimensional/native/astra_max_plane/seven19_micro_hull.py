"""DISCOVERY ONLY: warm joint column-generation restricted to physically real dense extra rows. Entire ambient geometry is intentionally not stored. Every discovered integer vector must be separately subjected to the streamed complete Cramer catalogue before using it as an exclusion."""
from pathlib import Path
import os,sys,subprocess
from seven19_eight_native import setup
from seven19_response_hull import go
def run(parent,g,base,nn):
 parent=Path(parent);g=int(g);nn=int(nn);r=parent/f'micro-{g}-{nn}';r.mkdir(exist_ok=True);setup(r,g,base);f=r/f'{g}.native-in';raw=f.read_text().splitlines();nt,nf=map(int,raw[0].split());idx=1+nf+15;keep=[]
 for l in raw[idx:]:
  _,d,*a=map(int,l.split());v=[0]
  for x in a[:7]:v +=[t+x for t in v]
  if v.count(d)>=nn:keep.append(l)
 ff=r/'dense.in';ff.write_text(f'{len(keep)} {nf}\n'+'\n'.join(raw[1:idx]+keep)+'\n');subprocess.run([parent/'atlas',ff,r/f'{g}.raw'],check=True);s=r/'native.so'
 if not s.exists():s.symlink_to(parent/'native.so')
 snap=parent/f'conservative-{g}';caps=parent/f'conservative-{g}.bounds'
 pres=r/'base';pres.write_bytes(snap.read_bytes());Path(str(pres)+'.caps').write_bytes(caps.read_bytes())
 os.environ.update(SEVEN_RANK_BOUND='11',SEVEN_REQUIRE_MINIMAL='1',SEVEN_TRANSFER_SNAPSHOT=str(pres));go(r,g,0,2)
if __name__=='__main__':run(*sys.argv[1:])

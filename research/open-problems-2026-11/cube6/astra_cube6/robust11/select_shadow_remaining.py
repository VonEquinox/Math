"""Select every signed profile not yet covered by an already completed native or unrestricted integer terminal. Save a disjoint, locally verifiable ledger."""
from pathlib import Path
from sys import argv
import json
p=int(argv[1]);R=[list(map(int,l.split()))for l in Path(f'p{p}-necessary.in').read_text().splitlines()];K={}
for l in Path('p14-hard-up.in').read_text().splitlines():
 z=list(map(int,l.split()));K[(*z[1:5],*z[-7:-4],z[-3])]=z[0]
ff=['p14-hard-free.log','p14-b1-free.log','p14-extra-hard.log','p14-last-hard.log','free-b8-ls.log','free-edge-control.log','free-p15-end.log','free-frechet-53.log'];ff=[f for f in ff if Path(f).exists()];fx=[f for f in [f'p{p}-soft-bal.log',f'p{p}-tail-bal.log'] if Path(f).exists()];free={int(v[1]):f for f in ff for l in Path(f).read_text().splitlines()if(v:=l.split())[0]=='KEY'and v[-2:]==['sat','0']};done={int(v[1]):f for f in fx for l in Path(f).read_text().splitlines()if(v:=l.split())[0]=='QUERY'and v[-2:]==['SAT','0']};out={}
for z in R:
 id=z[0];uid=K.get((*z[1:5],*z[-7:-4],z[-3]));out[id]=['fixed',done[id]]if id in done else['free',uid,free[uid]]if uid in free else['not-yet']
Path(f'p{p}-shadow-select.json').write_text(json.dumps(out,indent=1));print('signed total',len(R),'still needed',len([i for i,v in out.items()if v==['not-yet']]),'IDs',[i for i,v in out.items()if v==['not-yet']]);

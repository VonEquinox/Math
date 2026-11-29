"""Solve selected original signature numbers using their local marked geometry. Write every successful new negative tree under a separate path, avoiding any race with other coarser price passes."""
from pathlib import Path
import json,sys,time
from seven19_bulk_orbit_prices import get
from seven19_orbit_integer import solve
def run(D,od,sec,other=()):
 D=Path(D);J=get(D/'deep.json');orig=json.loads((D/'ids').read_text());od=Path(od);od.mkdir(exist_ok=True,parents=True);others=[]
 for f in [str(D),*other]:
  p=Path(f);ii=json.loads((p/'ids').read_text());others.append((p/'cases',{o:k for k,o in enumerate(ii)}))
 for k,o in enumerate(orig):
  if any((p/f'case{m[o]:04d}.json').exists()and json.loads((p/f'case{m[o]:04d}.json').read_text())['st']=='NO' for p,m in others if o in m):continue
  x=solve(J,k,time.monotonic()+sec)
  if x['st']=='NO':(od/f'case{k:04d}.json').write_text(json.dumps(x,separators=(',',':')))
  print(o,k,x['st'],x.get('nodes'),flush=True)
if __name__=='__main__':run(sys.argv[1],sys.argv[2],float(sys.argv[3]),sys.argv[4:])

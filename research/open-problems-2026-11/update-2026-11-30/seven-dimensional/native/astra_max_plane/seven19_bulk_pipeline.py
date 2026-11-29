"""Seek more rigorous price certificates in unclosed signatures; heuristic YES in the orbit relaxation is NOT a geometric cover. Stops explicitly with open profiles when instructed."""
from pathlib import Path
import numpy as np,sys,json,os,time
from seven19_bulk_orbit_prices import get,bulk
from seven19_orbit_integer import solve
def run(f,od,batch,passes,sec):
 dr=Path(od);dr.mkdir(exist_ok=True,parents=True);J=get(f);M=len(J['profiles']);rng=np.random.default_rng(9177)
 for i in range(passes):
  rem=sorted(bulk(f,dr,160));print('pass',i,len(rem),flush=True)
  if not rem:return
  # Mix troublesome and new regions, excluding proved and relaxation-only YES. These YES branches stay unresolved for the source geometry.
  if len(rem)>batch:rem=rng.choice(rem,size=batch,replace=False)
  for k0 in rem:
   k=int(k0);z=solve(J,k,time.monotonic()+sec);fd=dr/f'case{k:04d}.json';tp=fd.with_suffix('.pending');tp.write_text(json.dumps(z,separators=(',',':')));os.replace(tp,fd)
  print('added clues',len(rem),flush=True)
if __name__=='__main__':run(sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]),float(sys.argv[5]))

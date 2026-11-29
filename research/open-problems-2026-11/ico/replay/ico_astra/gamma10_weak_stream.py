"""Continuously check weak demand<=11 among the 169640 actual original-P cyclic 10-failure orbits. A positive result requires that every exact 11-rectangle family in the actual restricted nonnegative Γ_D cone has been rejected; a node timeout or q<=10 is kept open. Use the independently generated physical stress coordinate catalog. No reactivation of the paused prior project."""
from gamma_dd_weak import *
from pathlib import Path
from time import sleep
import sys
def sweep(sh,mod,cap):
 dir=here;log=dir/f'gamma10_weak_{sh}_{mod}_{cap}.log';done=set()
 if log.exists():
  for line in log.read_text().splitlines():
   z=line.split()
   if z and z[0]=='CERT_OR_OPEN':done.add(int(z[1]))
 for step in range(20):
  src=[]
  for f in sorted(dir.glob('gamma_dd_ten_*.log')):
   for l in f.read_text().splitlines():
    t=l.split();
    if len(t)<6 or t[2]!='demand':continue
    i=int(t[0]);
    if i%mod!=sh or i in done:continue
    q=F(t[3]);
    if 10<q<=11:src.append((-q,i,t[1]));
  if not src:break
  for neg,i,t in sorted(src):
   st=go(10,list(map(int,t.split('_'))),cap);print('CERT_OR_OPEN',i,t,st,flush=True);done.add(i)
if __name__=='__main__':sweep(*map(int,sys.argv[1:]))

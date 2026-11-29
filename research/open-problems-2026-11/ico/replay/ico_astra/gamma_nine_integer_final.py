"""Final exact 9-deletion tier. Independent reverse-rank DD for every weak case. The full expensive double-description for all strong cases is also replayable via verify_tier_P_dd.py 9."""
from gamma_dd_weak import go,here,F
from pathlib import Path
import sys,json
from collections import Counter
def main(ix,st):
 ls=(here/'gale_stress9_orbit_list.dat').read_text().splitlines();out=[];ct=Counter();raw=Counter();lo=None
 for l in ls:
  a,b,*v=l.split();d='_'.join(v);x=F(json.loads((here/'gamma9_dd_certificates'/(d+'.json')).read_text())['q']);z=1 if x>11 else 0 if x==11 else -1;ct[z]+=1;raw[z]+=int(a)
  if z!=1:
   assert x>10;out.append(tuple(map(int,v)));lo=min(x,lo)if lo else x
 assert len(ls)==61135 and sum(raw.values())==7266420 and ct=={1:60910,0:75,-1:150};print('catalog',dict(ct),'physical',dict(raw),'lowest weak numeric',float(lo),flush=True)
 done=0
 for k,d in enumerate(out):
  if k%st!=ix:continue
  s=go(9,list(d),0,True);assert s=='NONE',(d,s);done+=1
 print('PASS all',done,'weak cyclic nine-sets on shard',ix,'/',st,'closed by exact integer/refined covers.',flush=True)
if __name__=='__main__':main(*map(int,sys.argv[1:]))

from original_balanced_low_endpoint import G,h
from fractions import Fraction as F
from collections import Counter
import json,sys
def go(ff=None):
 f=h/(ff or 'ten_seven_degree3_real_face.json');R=json.loads(f.read_text());known={tuple(map(int,l.split()[2:]))for l in(h/'gale_stress10_orbit_list.dat').read_text().splitlines()};weak=set()
 for f0 in h.glob('gamma10_weak_*_4000.log'):
  for l in f0.read_text().splitlines():
   s=l.split()
   if s and s[0]=='CERT_OR_OPEN'and s[-1]=='NONE':weak.add(s[2])
 state={};st=Counter();gp=[tuple(g[32+i]for i in range(30))for g in G]
 for k,j0 in R.items():
  d=tuple(map(int,k.split()));m=min(sum(1<<g[j]for j in d)for g in gp);u=tuple(i for i in range(30)if m>>i&1);ky='_'.join(map(str,u));fd=h/'gamma10_dd_certificates'/(ky+'.json')
  if u not in known:s='coloop'
  elif not fd.exists():s='missing'
  else:
   q=F(json.loads(fd.read_text())['q']);s='strict'if q>11 else'integer'if ky in weak else'weak'
  state[k]=(ky,s);st[s]+=1
 print('physical ten-set Γ cone cached coverage (fresh inverse-order verification not implied by this inventory)',st,flush=True)
 (h/'ten_seven_degree3_gamma_inventory.json').write_text(json.dumps(state,separators=(',',':'))+'\n');return state
if __name__=='__main__':go(*sys.argv[1:])

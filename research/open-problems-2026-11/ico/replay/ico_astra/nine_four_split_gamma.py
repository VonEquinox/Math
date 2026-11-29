"""Exact Γ_D obstruction in the actual ten failed blocks for the nine-direction, split weak-line pattern. A signed physical source need not itself be symmetric. Numerically suggested objective coefficients are rationalized then checked against every admissible rectangle by integer arithmetic. Use separately compiled reverse-order rank-DD on independent replay."""
import gamma_dd_weak as W
from gamma_dd_census import *
from pathlib import Path
from fractions import Fraction as Q
h=here
def run0(sh,mod,mode):
 droot=h/'nine_four_gamma';droot.mkdir(exist_ok=True);fd=droot/'gamma10_dd_certificates';fd.mkdir(exist_ok=True);W.here=droot;src=h/'gamma10_dd_certificates';stats=Counter()
 for i,line in enumerate((h/'nine_four_triple_tens.dat').open()):
  if i%mod!=sh:continue
  d=list(map(int,line.split()));k='_'.join(map(str,d));f=fd/(k+'.json');ext=src/(k+'.json');Y,n,m=catalog(d,'/tmp/ico_gam_dd_rank'if mode else'/tmp/ico_gam_dd')
  if (f if f.exists()else ext).exists():
   dat=json.loads((f if f.exists()else ext).read_text());w=[(i,Q(z))for i,z in dat['w']];q=audit(Y,w);assert n==dat['rays']and len(Y)==dat['rects']and str(q)==dat['q']
  else:
   assert not mode;w=weights(d,Y);q=audit(Y,w);dat=dict(w=[(j,str(x))for j,x in w],q=str(q),rays=n,rects=len(Y))
  if not f.exists():f.write_text(json.dumps(dat,separators=(',',':'))+'\n')
  if q>11:res='BOUND'
  elif q>10:res=W.go(10,d,1000000,rank=bool(mode))
  else:res='LOW'
  print(i,k,res,q,flush=True);stats[res]+=1
 print('PASS exact split-2+1 double source case gamma shard',sh,mod,'reverse?',mode,'verdict counts',dict(stats),flush=True)
if __name__=='__main__':run0(*map(int,sys.argv[1:]))

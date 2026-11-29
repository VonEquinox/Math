"""Snapshot *only* archived exact strict Γ_D ten-target quotas of original P, never uncertified/unseen/≤11. Every selected canonical D is an actual physical orbit representative; optional full replay recomputes its exact cone and integer quota test."""
from positive_orbits import G
from gamma_dd_census import catalog,audit
from pathlib import Path
from fractions import Fraction as Q
import hashlib,json,subprocess,sys
h=Path(__file__).resolve().parent

def main():
 o=h/'physical_ten_orbits_snapshot.dat';lines=[]
 if not o.exists()or '--update'in sys.argv:
  for l in (h/'gale_stress10_orbit_list.dat').read_text().splitlines():
   n,r,*d=map(int,l.split());k='_'.join(map(str,d));f=h/'gamma10_dd_certificates'/(k+'.json')
   if not f.exists():continue
   t=f.read_bytes();x=json.loads(t);q=Q(x['q']);
   if q>11:lines.append(f'{n} {sum(1<<i for i in d)} {q} {hashlib.sha256(t).hexdigest()}')
  o.write_text('\n'.join(lines)+'\n')
 else:lines=o.read_text().splitlines()
 if '--audit'in sys.argv:
  for l in lines:
   n,m,q,dig=l.split();d=[i for i in range(30)if int(m)>>i&1];f=h/'gamma10_dd_certificates'/('_'.join(map(str,d))+'.json');t=f.read_bytes();assert hashlib.sha256(t).hexdigest()==dig;X=json.loads(t);Y,r,m=catalog(d,'/tmp/ico_gam_dd_rank');assert len(Y)==X['rects']and r==X['rays']and audit(Y,[(i,Q(v))for i,v in X['w']])==Q(q)>11
 head=[' '.join(map(str,[g[32+i]for i in range(30)]))for g in G];assert len(head)==120;dat='\n'.join(head+[' '.join(l.split()[:2])for l in lines])+'\n';res=subprocess.run(['/tmp/ico_phys10make',h/'physical_ten_strict.bin'],input=dat,text=True,check=True,capture_output=True).stdout;print(res,flush=True)
if __name__=='__main__':main()

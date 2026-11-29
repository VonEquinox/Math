"""Census-level cross-check for the 5D polar section shore. Never reports an incomplete union as excluded.
--rerun rebuilds the new high-tier geometric searches from exact cone/input data, retaining all optional short circuits."""
import os,sys,subprocess,json
from collections import Counter
from itertools import combinations
from pathlib import Path
H=Path(__file__).resolve().parent
def load_expected():
 from positive_orbits import G
 from polar_partial_gamma import info
 pent=sorted(info()[3]);P={};oo={}
 for k in range(3,7):
  raw=set(combinations(pent,k));ls=[]
  while raw:
   d=min(raw);orb={tuple(sorted(g[i]for i in d))for g in G};assert orb<=raw;raw-=orb;ls.append(d)
  oo[k]=ls
 assert list(map(len,oo.values()))==[5,10,12,18]
 for l in (H/'five_dimensional_polar_dictionaries.dat').read_text().splitlines():
  nm,n0,*v=l.split();n=int(n0);c=list(map(int,v));assert n==len(set(c))==len(c)
  pairs=[m for m in c if m.bit_count()==2];g0={i:set()for i in range(11)}
  for e in pairs:
   i,j=[u for u in range(11)if e>>u&1];g0[i].add(j);g0[j].add(i)
  cc=[];remaining={i for i in range(11)if g0[i]}
  while remaining:
   i=min(remaining);co={i};prev=None
   while co!=prev:prev=co;co=set.union(co,*(g0[j]for j in co))
   remaining-=co;cc.append(sum(len(g0[j])for j in co)//2)
  single=sum(t.bit_count()==1 for t in c);q=len(pairs)+single;P[nm]=(n,q,single,sorted(cc))
 assert len(P)==1342
 E={};S3=set()
 for nm,(n,q,z,h)in P.items():
  if n<38 or q<3:continue
  assert not z and q<=6
  if q==3:
   if h==[3]:
    for d in ((0,2,8),(0,2,18)):S3.add(nm+'_D'+'_'.join(map(str,d)))
   continue
  for k in range(3,q+1):
   if k==3 and max(h)<3:continue
   if k==q and len(h)==2 and 1 in h:continue
   for d in oo[k]:
    if k==3 and d in ((0,2,16),(0,4,12)):continue
    E[nm+'_D'+'_'.join(map(str,d))]=(nm,q,n)
 assert len(S3)==48 and Counter(q for nm,q,n in E.values())=={4:1041,5:39,6:43};return P,E,S3
def call(cmd,**kw):return subprocess.run(list(map(str,cmd)),cwd=H,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1'),check=True,**kw)
def rerun():
 call([sys.executable,'verify_polar_three_failed.py']);call([sys.executable,'verify_polar_planar_three_short.py'])
 call([sys.executable,'verify_polar_value_capacity.py',0,4,12,'replay','table'])
 call([sys.executable,'polar_capacity_coverage.py','/tmp/ico_polar_sub_0_4_12.dat',0,4,12]);call(['g++','-O3','-std=c++17','polar_family_flow.cpp','-o','/tmp/ico_polar_families'])
 h=call(['/tmp/ico_polar_families',0],input=Path('/tmp/ico_polar_sub_0_4_12.dat').read_text(),text=True,capture_output=True);assert h.stdout.splitlines()[-1].startswith('NONE ')
 call(['g++','-O3','-std=c++17','gale_polar_forward.cpp','-o','/tmp/ico_polar_forward'])
 call([sys.executable,'-c','from gale_sign_planes import put;from reflection_search import F,fs;from residual_screen import div;put([tuple(div(x,F[f][1])for x in F[f][0])for f in fs])'])
 for k in (4,5,6):
  call([sys.executable,'polar_angular_outer.py',k])
  inp=Path('/tmp/ico_polar_outer'+str(k)+'.dat')
  with inp.open()as fi,(H/f'polar_outer_{k}_rerun.log').open('w')as fo:call(['/tmp/ico_polar_forward',10**11,8,'/tmp/ico_polar_outer'+str(k)+'_cones.dat'],stdin=fi,stdout=fo)
 call([sys.executable,'polar_all_rays_audit.py'])
def main():
 if '--rerun'in sys.argv:rerun()
 P,E,S3=load_expected();low=set()
 for n in ('gale_degen32run','gale_retry32d2','gale_cyclic32d3','gale_quota32d3','gale_tail32d3','gale_all36_32','gale_all37_32'):
  for l in (H/(n+'.log')).read_text().splitlines():
   s=l.split()
   if s and s[0]in P and s[-1]=='NONE':assert s[1:3]==['n,circuits','32']and int(s[3])==P[s[0]][0];low.add(s[0])
 assert {i for i,(n,*_)in P.items()if n<38}<=low
 assert Counter(q for n,q,z,h in P.values()if n>=38)=={0:46,1:103,2:184,3:178,4:114,5:3,6:1}
 assert Counter(tuple(h)for n,q,z,h in P.values()if n>=38 and q==3)=={(1,2):117,(1,1,1):37,(3,):24}
 seen3=set()
 for l in (H/'polar_3single_gamma_csp.log').read_text().splitlines():
  s=l.split();assert s[0]in S3 and s[-1]=='NONE';seen3.add(s[0])
 assert seen3==S3
 for name,num,den in [('0_2_16',11323389,1027165),('0_2_4_-1',11174692,1013307)]:
  d=json.loads((H/f'polar_value_exact_{name}.json').read_text());assert (d['demand'],d['max'])==(num,den)and num>11*den
 assert (H/'polar_sub_0_4_12_alt.log').read_text().splitlines()[-1].startswith('NONE ')
 done=set()
 for f in H.glob('polar_outer*log'):
  for l in f.read_text(errors='replace').splitlines():
   s=l.split()
   if s and s[0]in E and s[-1]=='NONE':
    assert s[1:3]==['n,circuits','32']and int(s[3])==E[s[0]][2];done.add(s[0])
 pending=set(E)-done
 print('5D polar: N<=37 exact NONE:',len({i for i,(n,*_)in P.items()if n<38}),'N>=38 <=2 shorts by global 3 failure:',333,'exactly 3 shorts all 178 excluded; high-type case census',Counter(q for nm,q,n in E.values()),'distinct exact NONE',Counter(E[s][1]for s in done),'pending',len(pending),'physical dictionary classes still live',len({E[s][0]for s in pending}),flush=True)
 if pending:
  print('OPEN: high-tier union incomplete; do not infer 5D obstruction.',flush=True);return
 print('PASS regular P° cannot be a 3-flat section of any 5-dimensional polytope with at most eleven vertices. By polarity P has no five-dimensional at-most-eleven-facet bounded projection. Together with the independently excluded opposite 5D shore, hypothetical width eleven now requires rank U, rank V >=7, with one shore 6D by Sylvester. UNRESTRICTED XC REMAINS 11 OR 12.',flush=True)
if __name__=='__main__':main()

"""For any actual h, split by original 41 count. State all-coverage CLI intervals explicitly; never substitute a default terminal limit."""
from pathlib import Path
from itertools import product
import subprocess,sys,os,hashlib,json
p=Path(__file__).resolve().parent;h=int(sys.argv[1]);groups=list(map(int,sys.argv[2:]));o=p/f'h{h}global';o.mkdir(exist_ok=True);J=[]
for w in groups:
 for B in(4,3,2,1,0):
  for a,c,e in product(range(6),range(5),range(7)):
   if 6*a+2*w+7*c+4*e!=27-h-B or 4*a+3*w+3*c+2*e>23:continue
   n=f'b{B}-a{a}w{w}c{c}e{e}';J.append(n);q=o/(n+'.in');g=o/(n+'-prep.log');f=o/(n+'-complete.log')
   if not q.exists():
    with g.open('w')as out:subprocess.run([str(p/('pair_boundary_slots_prep'if w>=3 else'pair_boundary_general_prep')),*map(str,(h,a,w,c,e,B)),str(q)],stdout=out,check=True)
   with q.open()as fi:h0,nf,ne,nb,nc,nlab,nr=map(int,fi.readline().split());assert(h0,nf,ne,nb,nc)==(h,a+w+c,e,B,25-2*h-2*B)
   with f.open('w')as out:r=subprocess.run([str(p/'pair_boundary_unrestricted_low'),str(q),'0',str(nr)],stdout=out)
   last=f.open().read().splitlines()[-1];print(n,'range',nr,'status',r.returncode,last,flush=True)
   if r.returncode==7:
    assert 'original ids' in last;Ids=list(map(int,last.split('original ids ')[1].split()));assert len(Ids)==27
    def comp(t,n,acc=()):
     if t==1:yield acc+(n,);return
     for i in range(n+1):yield from comp(t-1,n-i,acc+(i,))
    co=[tuple(1-j for j in c)for c in comp(7,5)];R=[co[j]for j in Ids];y=[sum(sum(row[j]for j in range(6)if v>>j&1)==1 for row in R)for v in range(64)];assert y[0]==0 and y[3]==h and all(y[v]>=11 for v in range(64)if v not in(0,3));(p/'FREE-PAIR-27-VERIFIED.json').write_text(json.dumps(dict(actual_h=h,rows=R,native=y,source=n),indent=1));break
   assert r.returncode==0 and last.startswith(f'COMPLETE h {h} high32 {nf} high221 {ne} selected high range 0 {nr} ')and last.endswith('native systems zero')
  if (p/'FREE-PAIR-27-VERIFIED.json').exists():break
 if (p/'FREE-PAIR-27-VERIFIED.json').exists():break
(o/('completed-w'+'-'.join(map(str,groups))+'.txt')).write_text(' '.join(J)+'\n')

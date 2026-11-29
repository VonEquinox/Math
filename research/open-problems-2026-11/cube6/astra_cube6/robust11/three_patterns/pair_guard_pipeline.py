from itertools import product
from pathlib import Path
import subprocess,sys,json
p=Path(__file__).resolve().parent;h,W,minB,maxB=map(int,sys.argv[1:]);o=p/f'guard-h{h}';o.mkdir(exist_ok=True)
def trailer(z):
 if not z.exists()or not z.stat().st_size:return ''
 with z.open('rb')as f:f.seek(max(f.seek(0,2)-480,0));return f.read().decode().splitlines()[-1]
for B in range(maxB,minB-1,-1):
 for a,w,c,e in product(range(6),range(8),range(5),range(7)):
  if (W>=0 and w!=W)or 6*a+2*w+7*c+4*e!=27-h-B or 4*a+3*w+3*c+2*e>23:continue
  n=f'b{B}-a{a}w{w}c{c}e{e}'
  if 4*a+3*w>3*h:print('ANALYTIC',n,flush=True);continue
  bas=p/f'h{h}global';done=trailer(bas/(n+'-complete.log'))
  if done.startswith('COMPLETE ')and done.endswith('native systems zero'):
   print('original complete',n,flush=True);continue
  q=o/(n+'.in');g=o/(n+'-prep.log');f=o/(n+'-complete.log')
  if not q.exists():
   with g.open('w')as out:subprocess.run([str(p/'pair_boundary_guard_prep'),*map(str,(h,a,w,c,e,B)),str(q)],stdout=out,check=True)
  with q.open()as fi:hh,nf,ne,nb,nc,nlab,nr=map(int,fi.readline().split());assert(hh,nf,ne,nb,nc)==(h,a+w+c,e,B,25-2*h-2*B)
  if not trailer(f).startswith('COMPLETE '):
   with f.open('w')as out:r=subprocess.run([str(p/'pair_boundary_unrestricted_low_extend'),str(q),'0',str(nr)],stdout=out)
   if r.returncode==7:
    L=trailer(f);Ids=list(map(int,L.split('original ids ')[1].split()));assert len(Ids)==27
    def comp(t,n,acc=()):
     if t==1:yield acc+(n,);return
     for i in range(n+1):yield from comp(t-1,n-i,acc+(i,))
    co=[tuple(1-j for j in c)for c in comp(7,5)];R=[co[j]for j in Ids];y=[sum(sum(row[j]for j in range(6)if v>>j&1)==1 for row in R)for v in range(64)];assert y[0]==0 and y[3]==h and all(y[v]>=11 for v in range(64)if v not in(0,3));(p/'FREE-PAIR-27-VERIFIED.json').write_text(json.dumps(dict(actual_h=h,rows=R,native=y,source=n),indent=1));sys.exit(7)
   assert r.returncode==0
  last=trailer(f);assert last.startswith(f'COMPLETE h {h} high32 {nf} high221 {ne} selected high range 0 {nr} ')and last.endswith('native systems zero');print(n,lab if (lab:=nlab)else 0,nr,last,flush=True)

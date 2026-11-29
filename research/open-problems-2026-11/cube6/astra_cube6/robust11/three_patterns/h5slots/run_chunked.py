"""Complete exact orbit ranges above early 100000 default; require contiguous disjoint case ledger before constructing its full trailer."""
from pathlib import Path
import sys,subprocess,concurrent.futures,collections,time
p=Path(__file__).resolve().parent;r=p.parent;n=sys.argv[1];inp=p/(n+'.in');total=int(inp.open().readline().split()[-1]);pieces=[]
def run(ij):
 i,j=ij;z=p/f'{n}-tail-{i}-{j}.log'
 with z.open('w')as o:subprocess.run([str(r/'pair_boundary_unrestricted_low'),str(inp),str(i),str(j)],stdout=o,check=True)
 return z
starts=[(i,min(i+20000,total))for i in range(100000,total,20000)]
with concurrent.futures.ThreadPoolExecutor(max_workers=3)as ex:parts=list(ex.map(run,starts))
while 1:
 primary=None
 for nm in('-complete.log','-alternative.log'):
  q=p/(n+nm)
  if q.exists()and q.stat().st_size:
   with q.open('rb')as f:f.seek(max(0,f.seek(0,2)-400));s=f.read().decode().splitlines()[-1]
   if s.startswith('COMPLETE '):primary=q;break
 if primary:break
 time.sleep(1)
pieces=[primary]+parts;at=0;nums=collections.Counter();out=p/(n+'-merged.log')
with out.open('w')as g:
 for q in pieces:
  src=q.open()
  for l in src:
   t=l.split()
   if t[0]=='case':assert int(t[1])==at;at+=1;g.write(l);continue
   assert t[:3]==['COMPLETE','h','5'] and int(t[11])==at and t[-3:]==['native','systems','zero']
   for k in ('pairs','reps','graphs','root-eligible','targets','matches','fourth','nodes'):nums[k]+=int(t[t.index(k)+1])
  src.close()
 assert at==total;z=inp.open().readline().split();print(f'COMPLETE h 5 high32 {z[1]} high221 {z[2]} selected high range 0 {at} pairs {nums["pairs"]} orbit reps {nums["reps"]} nonroot graphs {nums["graphs"]} root-eligible {nums["root-eligible"]} integral triangle targets {nums["targets"]} ternary high matches {nums["matches"]} full fourth {nums["fourth"]} exact orientation nodes {nums["nodes"]} native systems zero',file=g)
print('merged',n,at,flush=True)

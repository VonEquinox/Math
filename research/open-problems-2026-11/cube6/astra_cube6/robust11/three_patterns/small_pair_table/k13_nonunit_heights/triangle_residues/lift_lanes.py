"""Decompose difficult colour roots further, into every complete independent orbit of integral +3 lifts. Never assume solution invariance."""
from pathlib import Path
from itertools import permutations,combinations,combinations_with_replacement as mult
import math,json,hashlib,concurrent.futures,subprocess,sys
import root_lanes as roots
p=Path(__file__).resolve().parent;T=list(combinations(range(7),3));dd={t:i for i,t in enumerate(T)};coords={100*a+10*b+c:i for i,(a,b,c)in enumerate(T)};group=[]
for g in permutations(range(7)):group.append(tuple(dd[tuple(sorted(g[i]for i in q))]for q in T))
def parse(raw):
 v=[0]*35
 for s in raw.split()[5:]:
  a,u=map(int,s.split(':'));v[coords[a]]=u
 return tuple(v)
def lifts(src,l):
 a=parse(src);G=[g for g in group if all(a[t]==a[g[t]]for t in range(35))];assert G
 seen=set();num=0
 for s in mult(range(35),l):
  if s in seen:continue
  orb={tuple(sorted(g[i]for i in s))for g in G};assert min(orb)==s and seen.isdisjoint(orb);seen|=orb
  q=list(a)
  for i in s:q[i]+=3
  raw=f'leaf {sum(q)} orbit 1 signal '+' '.join(f'{100*a+10*b+c}:{v}'for(a,b,c),v in zip(T,q)if v);key=hashlib.sha256(raw.encode()).hexdigest()
  yield key,raw,s,len(orb)
 assert len(seen)==math.comb(34+l,l)
def ready():
 D=set()
 for f in p.glob('lift-lanes-*.jsonl'):
  for l in f.read_text().splitlines():
   try:r=json.loads(l)
   except json.JSONDecodeError:continue
   if r['verdict']=='NO':D.add((r['outer'],r['residue'],r['root']))
 return D
if __name__=='__main__':
 targets=[j for j in roots.all_targets()if j[2]>=1];jobs=[];done=roots.known()
 for j in targets:
  i,co,depth,base,shape,P,T0,W=j
  if(i,co)in done:continue
  for key,raw,add,sz in lifts(base,depth):jobs.append(((i,key,0,raw,shape,P,T0,W),co,add,sz))
 order={id:j for j,id in enumerate(roots.selectedids)};jobs.sort(key=lambda t:(order[t[0][0]],-t[0][-1],t[1],len(t[2])));fn=p/f'lift-lanes-{roots.prefix}.jsonl'
 for sec in roots.secs:
  d=ready();D=roots.known();rem=[a for a in jobs if(a[0][0],a[1],a[0][1])not in d and (a[0][0],a[1])not in D];print('depth≥1 labelled-lift representatives needed',len(rem),'limit',sec,flush=True)
  def f(z):
   j,r,add,sz=z;v=roots.check(j,sec,roots.mode)
   if v is not None:v.update(residue=r,additions=list(add),lift_orbit=sz)
   return v
  with concurrent.futures.ThreadPoolExecutor(max_workers=roots.threads)as pool:
   for v in pool.map(f,rem):
    if v is None:continue
    with fn.open('a')as o:o.write(json.dumps(v,separators=(',',':'))+'\n')
    if v['verdict']=='YES':print(v,flush=True);raise SystemExit()

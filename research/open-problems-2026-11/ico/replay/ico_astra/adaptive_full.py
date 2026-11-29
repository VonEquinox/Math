"""Full unrestricted 11-label adaptive RRCB separation using orbitwise pair constraints, with exact witnesses; ordinary overapproximation."""
from ordinary_candidates import *
from check_component import options,shore,DM
from collections import Counter,deque
import subprocess as sp
def get_components(path,limit=6000):
 if path.suffix=='.json':base=tuple(sorted(b for a,b in json.loads(path.read_text())['rectangles']))
 else:base=tuple(sorted(int(s.split()[1])for s in path.read_text().splitlines()[1:]))
 seen={base};q=deque([base])
 while q and len(seen)<limit:
  r=q.popleft();row=[shore(b)for b in r];m=[sum(1<<l for l,(a,b)in enumerate(zip(row,r))if a>>i&1 and b>>j&1)for i,j in E];a=[0]*11;b=[0]*11
  for x,z in enumerate(m):
   assert z
   if z&(z-1):continue
   l=z.bit_length()-1;i,j=E[x];a[l]|=1<<i;b[l]|=1<<j
  for l in range(11):
   for u in options(a[l],b[l]):
    if u==r[l]:continue
    t=tuple(sorted((*r[:l],*r[l+1:],u)))
    if t not in seen:seen.add(t);q.append(t)
 return seen
def run():
 idx={e:x for x,e in enumerate(E)};ap=[]
 from reflection_search import G
 for g in G:ap.append([idx[g[i],g[32+j]] for i,j in E])
 pid={};members=[]
 for x,y in strict:
  if(x,y)in pid:continue
  members.append(sorted({tuple(sorted((p[x],p[y])))for p in ap}));o=len(members)-1
  for p in members[-1]:pid[p]=o
 assert len(pid)==len(strict);print('strict pairs and orbits',len(pid),len(members),flush=True)
 def violations(r):
  row=[shore(b)for b in r];m=[sum(1<<l for l,(a,b)in enumerate(zip(row,r)) if a>>i&1 and b>>j&1)for i,j in E];assert all(m);P=[[]for _ in range(11)]
  for u,z in enumerate(m):
   if z and not z&(z-1):P[z.bit_length()-1].append(u)
  return Counter(pid[x,y]for q in P for x,y in combinations(q,2)if (x,y)in pid)
 start=[here/'component_best.txt']+sorted(here.glob('ordinary_cover_*.json'));profiles=[]
 for ss in start:
  sols=get_components(ss,400);print('component seed',ss.name,len(sols),flush=True)
  profiles+=list(map(violations,sols))
 P=[set(p)for p in profiles];used=set()
 while P:
  c=Counter(o for p in P for o in p);o,n=c.most_common(1)[0];used.add(o);P=[p for p in P if o not in p];print('cut orbit',o,'size',len(members[o]),'example',[E[i]for i in members[o][0]],'remaining known',len(P),flush=True)
 path='/tmp/ico_adaptive.cnf';Z=ordinary(path);work=sp.Popen(['/tmp/ico_sat_incr',path,'11','32','30'],text=True,stdin=sp.PIPE,stdout=sp.PIPE,bufsize=1);history=[]
 def add_orb(o):
  for x,y in members[o]:
   for l in range(11):work.stdin.write('a '+' '.join(str(v) for k in range(11)if k!=l for v in (Z[x][k],Z[y][k]))+' 0\n')
 for o in sorted(used):add_orb(o)
 while True:
  work.stdin.write('s\n');work.stdin.flush();res=list(map(int,work.stdout.readline().split()))
  if res[0]!=10:print('solver returned',res[0],flush=True);break
  c=violations(tuple(res[2::2]));print('adaptive cover',sum(c.values()),'violated orbits',len(c),'added so far',len(used),flush=True);assert not set(c)&used
  if not c:(here/'adaptive_refined_cover.json').write_text(json.dumps(list(zip(res[1::2],res[2::2])))+'\n');break
  n,o=max((z/l**.5,i)for i,z in c.items() for l in [len(members[i])]);used.add(o);add_orb(o);history.append({'cover':list(zip(res[1::2],res[2::2])),'conflicts':sum(c.values()),'added':o});(here/'adaptive_history.json').write_text(json.dumps({'initial_orbits':sorted(used-{h['added']for h in history}),'history':history})+'\n')
if __name__=='__main__':run()

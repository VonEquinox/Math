"""All lift stages over the width-twenty modular feasibility overgroup. Enumerate full PG lines by an integer table, locate all actual F11 planes by finite joins, then classify exact real common-face lifts and coefficient-level partitions over Q(phi). Superset only until physical endpoint height requirements are imposed."""
from polar_b19_geometry import *
from itertools import chain
import subprocess,io
def main():
 p=11;nr,sm,dc,axes,d,fx=build(11,4,True);h=Path(__file__).resolve().parent;D=json.loads((h/'polar_balanced_equivariant_p11r4.json').read_text());stats={i:a['status']for f in(h/'polar_b20_slope_status').glob('*.json')for a in[json.loads(f.read_text())]for i in a['ids']};R=[(i,n,C)for i,n,C in D['orbits']if stats[i]!='NONE'];by={int(g[i]):i for g in fx.values()for i,n,C in R};allv=set(by);aout=io.StringIO();print(len(d),len(allv),file=aout)
 for v in d:print(*v,file=aout)
 print(*sorted(allv),file=aout);z=subprocess.run(['/tmp/ico_polar20_lines'],input=aout.getvalue(),text=True,capture_output=True,check=True);allL={frozenset(map(int,line.split()))for line in z.stdout.splitlines()};print('overgroup',len(allv),'complete F11 projective lines',len(allL),flush=True)
 thru=defaultdict(list)
 for L in allL:
  assert len(L)==12
  for i in L:thru[i].append(L)
 print('complete line degree distribution',dict(Counter(map(len,thru.values()))),'max',max(map(len,thru.values())),flush=True)
 pair={tuple(sorted((i,j))):L for L in allL for i,j in combinations(L,2)};planes=set();seen=set()
 for v,LL in thru.items():
  if len(LL)<12:continue
  for L,M in combinations(LL,2):
   o=(L,M) if sorted(L)<sorted(M) else(M,L)
   if o in seen:continue
   a=next(iter(L-{v}));N=[pair.get(tuple(sorted((a,j))))for j in M-{v}]
   if None in N:continue
   plane=frozenset(set.union(set(L),*(set(T)for T in N)));assert len(plane)==133
   # Having all points is equivalent for a whole plane. All of its lines are full and have 12 points.
   planes.add(plane);lines={T for i in plane for T in thru[i] if T<=plane};assert len(lines)==133
   for U,V in combinations(lines,2):seen.add((U,V) if sorted(U)<sorted(V)else(V,U))
 print('complete F11 planes',len(planes),flush=True)
 @lru_cache(None)
 def ann(c):return ker([w for w,m in zip(nr,sm)if not(m&~dc[c])])
 @lru_cache(None)
 def ker0(C):
  rows=[w for c in C for w in ann(c)];return ker(rows)if rows else [[(int(j==i),0)for j in range(5)]for i in range(5)]
 def actmask(c,g):return sum(1<<g[j]for j in range(32)if c>>j&1)
 fc={};ct=Counter()
 for i,n,C in R:
  L=ker0(tuple(C));ct[(len(L),len(levels(L)))]+=n
  for g,a in zip(G,axes):
   v=int(fx[a][i]);new=set(actmask(c,g)for c in C)
   if v in fc:assert fc[v]==new
   else:fc[v]=new
 print('one-residue lower kernels (dim, coefficient functional levels) multiplicity',dict(ct),flush=True)
 out={}
 for name,F in [('line',allL),('plane',planes)]:
  todo=set(F);reps=[];counts=Counter()
  while todo:
   T=min(todo,key=lambda x:sorted(x));o={frozenset(int(g[i])for i in T)for g in fx.values()};assert o<=todo;todo-=o;C=tuple(sorted(set.intersection(*(fc[i]for i in T))));K=ker0(C);lv=len(levels(K));counts[(len(K),lv)]+=len(o);print(name,'orbit',len(o),'kernel',len(K),'levels',lv,'common faces',len(C),'residue reps',sorted({by[i]for i in T}),flush=True);reps.append([sorted(T),len(o),list(C),len(K),lv])
  print(name,'kernel/levels total',dict(counts),flush=True);out[name]=reps
 out['point']=[[i,n,len(ker0(tuple(C))),len(levels(ker0(tuple(C)))),C]for i,n,C in R];(h/'polar_b20_lift_stage.json').write_text(json.dumps(out,separators=(',',':'))+'\n')
if __name__=='__main__':main()

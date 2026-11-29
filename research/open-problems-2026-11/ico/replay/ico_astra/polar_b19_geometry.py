"""Analyze the deliberately overlarge width-19 modular survivor locus in PG(4,11) via exact incidence, never counting a timeout as an exclusion. Determine whether complete lines/planes force true kernels into manageable low-dimensional strata, and how many single modular residue classes have zero common physical lift. Necessity only."""
from polar_balanced_equivariant_lines import *
from collections import defaultdict
def levels(K):
 # Row-vectors of the zone-coordinate functionals on an entire kernel (include sixth zero gauge).
 if not K:return ()
 return tuple(sorted({tuple(z[i]for z in K) if i<5 else tuple(O for _ in K)for i in range(6)}))
def go():
 p=11;nr,sm,dc,axes,d,fx=build(11,4,True);h=Path(__file__).resolve().parent;D=json.loads((h/'polar_balanced_equivariant_p11r4.json').read_text());stats={i:a['status']for f in(h/'polar_b19_slope_status').glob('*.json')for a in[json.loads(f.read_text())]for i in a['ids']};R=[(i,n,C)for i,n,C in D['orbits']if stats[i]!='NONE'];allv={int(g[i])for g in fx.values()for i,n,C in R};assert len(allv)==646;di={w:i for i,w in enumerate(d)}
 def nf(v):
  a=next(x for x in v if x%p);t=pow(a,-1,p);return tuple((t*x)%p for x in v)
 def line(s,t):return frozenset([t]+[di[nf(tuple(a+j*b for a,b in zip(d[s],d[t])))]for j in range(11)])
 seen=set();allL=set()
 for s in allv:
  for t in allv:
   if t<=s or(s,t)in seen:continue
   L=line(s,t);el=sorted(L&allv);seen.update(combinations(el,2))
   if len(el)==12:allL.add(L)
 thru=Counter(i for L in allL for i in L);assert len(allL)==45 and max(thru.values())==10;print('admitted overgroup',len(allv),'all literal projective full F11 lines',len(allL),'max per point',max(thru.values()),'line-degree dist',Counter(thru.values()),'so no plane via max<12?',max(thru.values())<12,flush=True)
 def gact(L,g):return frozenset(int(g[i])for i in L)
 @lru_cache(None)
 def ann(c):return ker([w for w,m in zip(nr,sm)if not(m&~dc[c])])
 @lru_cache(None)
 def ker0(C):
  rows=[w for c in C for w in ann(c)];return ker(rows)if rows else [[(int(j==i),0)for j in range(5)]for i in range(5)]
 lifts={};by={};su=Counter()
 for i,n,C in R:
  for g in fx.values():by[int(g[i])]=i
  K=ker0(tuple(C));assert (i==127)==(not K);assert len(K)<=2 and len(levels(K))<=3;su[len(K)]+=n;print('rep',i,'mod dir',d[i],'orbit',n,'possible face count',len(C),'intersection dimension all true spans',len(K),'basis',K,flush=True);lifts[i]=K
 assert su=={1:301,2:315,0:30};print('zero nonzero exact common real pencils grouped',dict(su),flush=True)
 orbs=[];todo=set(allL);ainds={d:i for i,d in enumerate(d)};fc={}
 # Regenerate true eligible C list in the correct physical target labels, not just representatives.
 def actmask(c,g):return sum(1<<g[j]for j in range(32)if c>>j&1)
 for i,n,C in R:
  for g,a in zip(G,axes):
   v=int(fx[a][i]);new=set(actmask(c,g)for c in C)
   if v in fc:assert fc[v]==new
   else:fc[v]=new
 while todo:
  L=min(todo,key=lambda x:sorted(x));orb={gact(L,g)for g in fx.values()};assert orb<=todo;todo-=orb;F=tuple(sorted(set.intersection(*(fc[i]for i in L))));K=ker0(F);assert len(K)==2 and len(levels(K))<=3;print('FULL LINE ORBIT',len(orb),'reps',sorted({by[i]for i in L}),'common allowed faces',len(F),'intersection of all exact true common-face spans',len(K),K,flush=True);orbs.append([sorted(L),len(orb),list(F),len(K)])
 assert sorted(t[1]for t in orbs)==[15,30]
 print('PASS all positive-dimensional slope kernels fit a physical continuous pencil with <=3 levels; every isolated lift except the explicit residue-127 orbit is forced to <=3 levels or gives a dimensional contradiction.',flush=True)
 (h/'polar_b19_lift_stage.json').write_text(json.dumps({'points':[[i,n,len(lifts[i]),C]for i,n,C in R],'lines':orbs,'degrees':dict(thru)},separators=(',',':'))+'\n')
if __name__=='__main__':go()

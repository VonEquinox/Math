"""All simple K6 graphs and r <= 3 spokes: choose explicit star complement, only fix actually present cuts. No invariant covering assumption."""
from near_dual import *
import argparse
ap=argparse.ArgumentParser();ap.add_argument('r',type=int);args=ap.parse_args();r=args.r;m=6-r;f=tuple((1|(1<<i))for i in range(1,7-r));norms=[t for t in units if groups[t][2]!=(0,0,0,0,0,1,1)];assert len(norms)==6;ctr=1
gg=[mp for _,mp in perms if mp[1]==1 and set(mp[s]for s in f)==set(f)];V0=set(V);marks=[]
while V0:
 v=min(V0);orb={mp[v]for mp in gg};assert orb<=V0;V0-=orb;marks.append(v)
inds=[j for j,v in enumerate(V)if v.bit_count()==1 and v!=1 or v.bit_count()==2 and v&1];ci=ix[1];wtloc=np.zeros(63,dtype=np.int64);wtloc[ci]=5;wtloc[inds]=1
q=12-r;nb=(15+r)*np.asarray(cw[0])-11*score;root0=np.asarray([sum(int(e&s).bit_count()==1 for e in E if e not in f)for s in V]);localcap=[A@wtloc for _,_,_,_,A in groups];s1=[A[:,ci]for _,_,_,_,A in groups];joint=[]
for t,cs in enumerate(localcap):
 if groups[t][2]!=(0,0,0,0,0,1,1): assert cs.max()<=10
 joint.append([max((int(a)for a,h in zip(cs,s1[t])if h==i),default=-100)for i in (0,1)])
def gen(N):
 for cut in it.combinations(range(N+5),5):
  yield tuple(b-a-1 for a,b in zip((-1,)+cut,cut+(N+5,)))
rows=[];prof=0;phase=collections.Counter()
for j in [-1]+spec:
 N=q-(j>=0)
 for uu in gen(N):
  sel=[(t,c)for t,c in zip(norms,uu)if c]+([(j,1)]if j>=0 else [])
  z=nb+sum(c*groups[t][3]for t,c in sel)
  if np.maximum(0,-z).sum()>2:continue
  prof+=1
  for v in marks:
   if v!=1 and r==0:continue # K6 capacity q=12 forbids only one center deficit
   ps=1+(v.bit_count()==1);dcnt=np.bincount(lev[[ci,ix[v]]],minlength=3);ep=z+dcnt
   if min(ep)<0:continue
   lw=0 if j<0 else 60-groups[j][0]
   if lw>13+weight[ix[v]]:continue
   if ps==1 and(ep[0] or lw):continue
   if ps==2 and(ep[0]>=2 or lw and(ep[0]>=1 or 23-lw<=6)):continue
   demand=11-root0.copy();demand[ci]-=1;demand[ix[v]]-=1;A=int(demand[ci]);Z=int(demand@wtloc)
   # Exact max-local-capacity conditioned on number of remaining planes hitting the center.
   dp=[0]+[-10000]*q
   for t,c in sel:
    a,b=joint[t]
    for k in range(c):dp=[max(dp[h]+a,(dp[h-1]+b if h else -10000))for h in range(q+1)]
   if dp[A]<Z:phase['integral_local_aggregate']+=1;continue
   rows.append((prof,1,v,sel));phase['native']+=1
out=P/('k6-star'+str(r)+'.in')
with out.open('w')as o:
 print(len(groups),file=o)
 for i,(wt,d,a,z,AA)in enumerate(groups):
  cv=[sum(int(y)<<j for j,y in enumerate(gg))for gg in AA];print(i,d,*a,len(cv),*cv,file=o)
 print(len(rows),file=o)
 for k,u,v,sel in rows:print(0,k,m,*f,u,v,len(sel),*(v for T in sel for v in T),file=o)
print('K6 star r=',r,'missing',f,'stabilizer',len(gg),'second weak vertex orbits',len(marks),'at most two signed layer deficit candidate profiles',prof,'remaining',phase,flush=True)

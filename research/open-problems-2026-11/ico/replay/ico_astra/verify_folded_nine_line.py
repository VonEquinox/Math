"""Second exact algorithm: use the genuine full product of source slot permutations within rays, and orbit representatives under the actual stabilizer of every already assigned face. Recompute all valid raw face patterns by intersections. Does not use the C++ lex-leader or its chosen branch order; positive interior polar targets may not be assumed extreme."""
from folded_nine_native_data import *
from itertools import permutations,product
from functools import lru_cache
from collections import Counter
def go():
 d=json.loads((h/'folded_native_polar_cones.json').read_text());B=load(True);raw=[];nall=0
 for l in(h/'folded_nine_signed_charts.dat').open():
  w=l.split()
  if w[1]!='1':continue
  i,m,z,mu,C=int(w[0]),int(w[2]),int(w[3]),w[4],tuple(map(int,w[6:]));raw.append((i,z,mu,C))
 assert [(i,z,v,len(C))for i,z,v,C in raw]==[(0,0,'dg',18),(1,0,'ef',20),(489,1,'df',16),(490,1,'ee',17)]
 for si in (0,1):
  D=d[si];S=B if not si else list(zip(*B));E=D['extreme'];C0=D['cols'];T=D['surface'];m=len(S);nv=len(E);fbit=[sum(1<<j for j,p in enumerate(E)if C0[p]>>t&1)for t in range(m)];hbit=[sum(1<<j for j,p in enumerate(T)if p>>t&1)for t in range(m)];piv=ref(list(zip(*S)))[0];Y=[[S[k][j]for k in piv]for j in E];ma={q:sum(1<<j for j,p in enumerate(Y)if dot(p,ker([Y[k]for k in q])[0])==O)for q in combinations(range(nv),3)};bad=[(f,j,g,k)for f,g in combinations(range(m),2)for j in range(nv)for k in range(nv)if sign(sub(mul(S[f][E[j]],S[g][E[k]]),mul(S[f][E[k]],S[g][E[j]])))>0]
  @lru_cache(None)
  def rk(x):
   if x.bit_count()<=3:return x.bit_count()
   three=tuple(j for j in range(nv)if x>>j&1)[:3];return 4 if x&~ma[three]else 3
  for i,z,mu,C in raw:
   if len(C)<nv:print('independent native one-dimensional quotient',si,i,'extremal count contradiction',flush=True);continue
   N=len(C);ix={v:j for j,v in enumerate(C)};F={(1<<N)-1}
   for k in range(9):
    h0=sum(1<<j for j,c in enumerate(C)if not c>>k&1);F|={v&h0 for v in F}
   @lru_cache(None)
   def support(x):
    y=0
    while x:
     c=x&-x;y|=C[c.bit_length()-1];x^=c
    return y
   @lru_cache(None)
   def ub(x):
    v=support(x);return v.bit_count()-bool(v>>z)
   groups=[];off=0
   for k in[z,*(ord(v)-97 for v in mu)]:
    groups.append(tuple(range(off,off+k)));off+=k
   assert off==9;G=[]
   for L in product(*(permutations(g)for g in groups)):
    p=sum((tuple(y)for y in L),());per=[]
    for c in C:per.append(ix[sum(1<<p[k]for k in range(9)if c>>k&1)])
    G.append(tuple(per))
   F=tuple(sorted(F));mp=tuple({x:sum(1<<p[k]for k in range(N)if x>>k&1)for x in F}for p in G);nn=[0];sol=[]
   def rec(W,assigned,perm):
    nn[0]+=1
    if len(assigned)==m:
     for col in C0:
      v=(1<<N)-1
      for f,p in assigned.items():
       if col>>f&1:v&=p
      if not v or any(not col>>f&1 and not v&~b for f,b in assigned.items()):return
     O0={}
     for a,b,_ in W:
      if not a:continue
      assert a.bit_count()==1;j=a.bit_length()-1
      for f,p in assigned.items():
       if fbit[f]>>j&1:continue
       q={c&~support(p)for k,c in enumerate(C)if b>>k&1}
       if len(q)==1 and next(iter(q)).bit_count()==1:O0[f,j]=next(iter(q))
     if any(O0.get((f,j),-1)==O0.get((g,k),-2)for f,j,g,k in bad):return
     sol.append(1);return
    best=None
    for f in range(m):
     if f in assigned:continue
     opts=set();q=fbit[f];g=hbit[f]
     for p in F:
      ok=True
      for a,b,c in W:
       for d,e,nat in [(a&q,b&p,c&g),(a&~q,b&~p,c&~g)]:
        if d.bit_count()>e.bit_count()or e and not nat or rk(d)>ub(e):ok=False;break
       if not ok:break
      if ok:opts.add(p)
     if not opts:return
     reps=[]
     while opts:
      p=min(opts);orb={mp[k][p]for k in perm};assert orb<=opts;opts-=orb;reps.append(p)
     if best is None or len(reps)<len(best[1]):best=(f,reps)
    f,reps=best
    for p in reps:
     nW=[]
     for a,b,c in W:
      for t,u,v in[(a&fbit[f],b&p,c&hbit[f]),(a&~fbit[f],b&~p,c&~hbit[f])]:
       if u:nW.append((t,u,v))
     A=assigned.copy();A[f]=p;PP=[k for k in perm if mp[k][p]==p];rec(nW,A,PP)
   rec([((1<<nv)-1,(1<<N)-1,(1<<len(T))-1)],{},list(range(len(G))));assert not sol;print('PASS independent full stabilizer-orbit no-budget native-coordinate four-dimensional exclusion, side/chart/nodes',si,i,nn[0],flush=True)
 print('PASS both shores: no nine-source folded outer of dimension at most four. Unrestricted width-nine folded residual still open; a width-nine candidate must have a five-dimensional shore.',flush=True)
if __name__=='__main__':go()

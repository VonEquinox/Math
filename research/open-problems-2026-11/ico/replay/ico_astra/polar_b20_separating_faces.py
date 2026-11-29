"""A true supporting facet of the variable T separates EACH missing canonical extremum. Root four affinely independent extreme T vertices on this (unknown) facet. Compute all necessary zero/positive patterns for its possible rows over every coordinate interval. Conditional orientations never trust a floating sign or require an unspecified entry."""
from polar_b20_moving_facets import *
from itertools import permutations
from math import factorial
def research(k,r):
 V,I=raw(k,r);n=len(I);m0=sum(len(i)==1 for i in I);W=[i[0]for i in I];miss=sorted({i[-1] for i in I if len(i)>1});fx=list(range(m0,20));X=[*I,*[(W[i],)for i in fx],*[(m,)for m in miss]];P=n+len(fx);mu=1<<P
 @lru_cache(None)
 def dt(t):
  if not t:return(1,0)
  d=len(t)-1;s=O
  for j,i in enumerate(t):
   v=mult(V[i][d],dt(t[:j]+t[j+1:]));s=A(s,v if (j+d)%2==0 else Z(v))
  return s
 @lru_cache(None)
 def sn(t):
  if len(set(t))<5:return 0
  q=sign(dt(tuple(sorted(t))));return -q if sum(i>j for a,i in enumerate(t)for j in t[a+1:])%2 else q
 vals={}
 for c in combinations(range(20),4):
  a=[]
  for j,v in enumerate(X):
   if j in c:a.append((0,0,0));continue
   z=[sn(t)for t in product(*(X[i]for i in c),v)];a.append((min(z),max(z),z[0]))
  vals[c]=a
 # Positions 0..19 are the 20 actual T vertices: retained originals + unknown on intervals. The remaining X positions (<P) are also the true physical p on affected old edges, not a duplicate numeric copy of the latent point.
 _,E,_,_=inf(k);ids={u[0]:i for i,u in enumerate(I[:m0])};adj={m:{ids[next(a for a in e if a!=m)]for e in E if m in e}for m in miss};ALL={};stats={};eff=[]
 for j0,m in enumerate(miss):
  opt={};other=Counter()
  for c,tt in vals.items():
   for sg in(1,-1):
    t=tt if sg==1 else[(-v,-u,-p)for u,v,p in tt];a,b,base=t[P+j0]
    if a>=0:continue # cannot be <0 even at any joint real parameter
    mm=t[:P]
    if any(v<0 or v==0 and o<0 and a==v for a,v,o in mm):continue
    z=sum(1<<j for j,(a,v,o)in enumerate(mm)if v==0);p=sum(1<<j for j,(a,v,o)in enumerate(mm)if a>=0 and o>0);ap=sum(1<<j for j in adj[m]);p|=ap
    if z&p:continue
    assert all(z>>j&1 for j in c)
    opt.setdefault((z,p),(c,sg));other['raw']+=1
  # Being able to satisfy a weak pattern is necessary, not sufficient; ignore all stronger options already subsumed by a weaker one.
  Q=sorted(opt,key=lambda x:(int.bit_count(x[0])+int.bit_count(x[1]),*x));R=[]
  for z,p in Q:
   if any(not(q&~z)and not(u&~p)for q,u in R):continue
   R.append((z,p))
  ALL[m]=[(z,p,*opt[(z,p)])for z,p in R];stats[m]=[other['raw'],len(opt),len(R)];eff.append(len(R))
 print('uniform source row ranges for an actual moving separating facet: actual 20 vertices plus',len(fx),'fixed old targets; each absent node must select a candidate',k,r,stats,flush=True);out=dict(k=k,r=r,a=m0,physical=P,menus=ALL,stats=stats);(h/f'polar_b20_sep_{k}_{r}.json').write_text(json.dumps(out,separators=(',',':'))+'\n');return out
if __name__=='__main__':research(*map(int,sys.argv[1:3]))

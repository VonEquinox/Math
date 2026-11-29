"""Fresh full real-orbit catalog, simultaneous type/sixth/ternary sieve for the 7-cut layer, not restricted to an above-weight-44 list."""
from verify_seven_syndrome import off,reach,sy,target,degrees,W4,W6,V,itertools,math,collections
from pathlib import Path
from functools import lru_cache
import sys,argparse
P=Path(__file__).resolve().parent
def geo():
 ret=set()
 for ln in (P.parents[2]/'astra_clifton4/real_orbits6.tsv').read_text().splitlines():
  d,*a,m=map(int,ln.split());ret.add((d,tuple(sorted(a+[2*d-sum(a)]))))
 assert len(ret)==243
 return sorted(ret)
@lru_cache(None)
def hits(da):
 d,a=da;return [v for v in V if sum(z for i,z in enumerate(a)if v>>i&1)==d]
@lru_cache(None)
def moments(da):return {w:sum((-1)**((v&w).bit_count())for v in hits(da))for w in W4+W6}
@lru_cache(None)
def nums(da):return tuple(sum(v.bit_count()==i for v in hits(da))for i in (1,2,3))
@lru_cache(None)
def wgt(da):
 s,b,t=nums(da);return 10*s+2*b+t
@lru_cache(None)
def perms(s):return set(itertools.permutations(s))
def plans(p=7):
 shapes=geo();cut=(1,(0,0,0,0,0,1,1));lo=(1,(-1,0,0,0,1,1,1));unit=[x for x in shapes if wgt(x)==60 and x!=cut];non=[x for x in shapes if 30<=wgt(x)<60]
 assert len(unit)==6 and cut in shapes and lo in unit and max(wgt(c)for c in shapes if wgt(c)<60)==48
 assert sum((10,2,1)[v.bit_count()-1]for v in V)==147 and 25*60-10*147==30 and 3*(60-48)>30
 ct=[nums(x)for x in unit]
 for m in range(3):
  n=25-p-m;uu=[]
  for sep in itertools.combinations(range(n+5),5):
   z=(-1,)+sep+(n+5,);q=tuple(z[i+1]-z[i]-1 for i in range(6));a,b,c=[sum(q[j]*ct[j][k]for j in range(6))+p*nums(cut)[k]-10*len([v for v in V if v.bit_count()==k+1])for k in range(3)]
   if a+7*m>=0 and b+21*m>=0 and c+35*m>=0:uu.append((q,a,b,c))
  for cs in itertools.combinations_with_replacement(non,m):
   if sum(60-wgt(c)for c in cs)>30:continue
   u,v,w=[sum(nums(c)[j]for c in cs)for j in range(3)]
   for q,x,y,z in uu:
    if x+u<0 or y+v<0 or z+w<0:continue
    ty=[s for s,n in zip(unit,q)if s!=lo for _ in range(n)]+list(cs)
    yield sorted(ty),q[unit.index(lo)],(x+u,y+v,z+w)
def sixth(tys):
 ss={(0,)*7}
 for c in tys:
  sig=tuple(moments(c)[127^(1<<i)]for i in range(7));o=perms(sig)
  ss={tuple(sorted(a+b for a,b in zip(x,y)))for x in ss for y in o}
 return ss
def systems(cs):
 def sub(ax):
  if len(ax)==len(cs):yield ax;return
  d,a=cs[len(ax)]
  if not ax:yield from sub([(d,a)]);return
  labs=[tuple(h[i]for k,h in ax)for i in range(7)]
  for q in perms(a):
   if any(q[i]>q[j]for i in range(7)for j in range(i+1,7)if labs[i]==labs[j]):continue
   yield from sub(ax+[(d,q)])
 yield from sub([])
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--step',choices=('sixth','all'),default='all');ap.add_argument('--cuts',type=int,default=7);a=ap.parse_args();stats=collections.Counter()
 for i,(tys,h,sbt)in enumerate(plans(a.cuts)):
  stats['root']+=1;ok=set()
  for sig in sixth(tys):
   d=degrees({127^(1<<j):w for j,w in enumerate(sig)},sbt,off)
   if d is not None:ok.add(sig)
  if not ok:continue
  stats['pass6-families']+=1
  print('profile',i,'high',[(wgt(c),c)for c in tys],'quartets',h,sbt,'sixth orbit signatures',len(ok),flush=True)
  if a.step=='sixth':continue
  if len(tys)==2 and tys==[(1,(-1,-1,0,1,1,1,1))]*2 and a.cuts==7:stats['hand']+=1;continue
  kept=0
  for ax in systems(tys):
   f={w:sum(moments(c)[w]for c in ax)for w in off};sig=tuple(sorted(f[127^(1<<i)] for i in range(7)))
   if sig not in ok:continue
   stats['sixth-placements']+=1;t=target(f,sbt,off)
   if t is not None and t in reach(sbt[2]):kept+=1;print('residual',ax,flush=True)
  print('passed-trit',kept,flush=True);stats['passes-trit']+=kept
 print('TOTAL',dict(stats),flush=True)
 if a.cuts==7 and a.step=='all':assert stats=={'root':41,'pass6-families':12,'hand':1,'sixth-placements':407,'passes-trit':0}
if __name__=='__main__':main()

"""Propose targeted integer rays only for 32 previously expensive 15-cut families. No negative claim from an LP solver."""
from pathlib import Path
from itertools import permutations
import sys,json,collections
p=Path(__file__).resolve().parent;sys.path.insert(0,str(p.parent))
from near_dual import np,groups,units,Mod,lev,V,ix,LPcache
src=p/'all15.in';f=src.open();nu=int(next(f));ids=[]
for t in range(nu):
 a=list(map(int,next(f).split()));match=[k for k in units if list(groups[k][2])==a[2:9]];assert len(match)==1;ids+=match
N=int(next(f));orig=json.loads((p.parent/'p15-shadow-select.json').read_text());hard={int(i)for i,v in orig.items()if v==['not-yet']};pack={int(s.split()[0])for s in(p/'rootpack.tsv').read_text().splitlines()if s[0].isdigit()};Q=collections.defaultdict(list);graphs={};fr={};pfc={}
for i,l in enumerate(f):
 z=list(map(int,l.split()));g,h,m=z[:3];F=tuple(z[3:3+m]);u,v,n=z[3+m:6+m];freq=tuple((ids[t],q)for t,q in zip(z[6+m::2],z[7+m::2]));graphs[g]=F;fr[h]=freq
 if i in pack or h not in hard:continue
 Q[g,h].append((i,u,v))
assert sum(map(len,Q.values()))==8938-2471
raw={z[0]:z for z in [list(map(int,l.split()))for l in (p.parent/'p15-necessary.in').read_text().splitlines()]};start,end=map(int,sys.argv[1:3]);out=(p/f'target-r{start}-{end}.jsonl').open('w');log=(p/f'target-r{start}-{end}-open.tsv').open('w');cnt=collections.Counter()
for g in range(start,end):
 F=graphs[g];demand=np.array([11-s.bit_count()*(7-s.bit_count())+sum((e&s).bit_count()==1 for e in F)for s in V]);cg=collections.Counter()
 for (gg,h),qs in Q.items():
  if gg!=g:continue
  tt,qn=zip(*fr[h]);orig=raw[h];B=orig[3];nz=orig[2].bit_count();C=13+(0,10,2,1)[nz]-2*B;assert C>=0;eq0=(lev==0)|((lev==1)&(B==0))|((lev==2)&(C==0))
  if tt not in LPcache:LPcache[tt]=Mod(tt)
  model=LPcache[tt];rem=set(qs)
  while rem:
   i,u,v=min(rem);eq=eq0.copy();eq[[ix[u],ix[v]]]=True;r=demand.copy();r[ix[u]]-=1;r[ix[v]]-=1;c=model.separate(r,qn,eq)
   if c is None:rem.remove((i,u,v));print(i,g,h,u,v,file=log);cg['LP unclosed']+=1;continue
   y,cap=c;origg=int(demand@y)-cap;killed=[]
   for ii,uu,vv in rem:
    M1=min(int(y[j])for j,s in enumerate(V)if s.bit_count()==2 and s not in (uu,vv));M2=min(int(y[j])for j,s in enumerate(V)if s.bit_count()==3 and s not in (uu,vv));margin=origg-int(y[ix[uu]])-int(y[ix[vv]])+B*M1+C*M2
    if margin>0:killed.append((ii,uu,vv,margin))
   assert any(t[0]==i for t in killed);out.write(json.dumps([list(map(int,y)),killed],separators=(',',':'))+'\n');rem.difference_update(t[:3]for t in killed);cg['rays']+=1;cg['excluded']+=len(killed)
 cnt.update(cg);print('graph',g,dict(cg),'total',dict(cnt),flush=True);out.flush();log.flush()
print('DONE',dict(cnt),flush=True)

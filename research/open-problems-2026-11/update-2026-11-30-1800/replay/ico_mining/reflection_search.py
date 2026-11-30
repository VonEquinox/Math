"""Exact H3-root folding search. Does not infer lower bounds for unrestricted xc."""
from construct_ico import *
from collections import deque,Counter
from heapq import heappush,heappop
from itertools import count

vs,F=build(); fs=list(F); norms=[F[f][0] for f in fs]
vi={v:i for i,v in enumerate(vs)}; fi={f:i for i,f in enumerate(fs)}
P=[]
for rt in vs:
 i=next(j for j,q in enumerate(rt) if q!=O)
 if sign(rt[i])<0: continue
 p=[]
 for v in vs:
  u=mul(dot(v,rt),(2,-1))
  t=[]
  for d,r in zip(v,rt):
   w=mul(u,r)
   assert w[0]%2==w[1]%2==0
   t.append(sub(d,(w[0]//2,w[1]//2)))
  p.append(vi[tuple(t)])
 q=[fi[tuple(sorted(p[i] for i in f))] for f in fs]
 rs=[sign(dot(rt,n)) for n in norms]
 cs=[sign(dot(rt,v)) for v in vs]
 P.append((tuple(q+p),rs,cs))
assert len(P)==15
ID=tuple(range(32))+tuple(range(30))
G={ID};free=[ID]
while free:
 h=free.pop()
 for g,_,_ in P:
  t=tuple(g[c+(i//32)*32] for i,c in enumerate(h))
  if t not in G:G.add(t);free.append(t)
assert len(G)==120

def tables(p, n):
 return tuple(tuple(sum(1<<p[i] for i in range(j,min(n,j+6)) if k & (1<<(i-j))) for k in range(64)) for j in range(0,n,6))
def action(T, m):
 out=0
 for a in T:
  out|=a[m&63]
  m>>=6
  if not m:break
 return out
Gtab=[(tables(g[:32],32),tables(g[32:],30)) for g in G]
def canonical(a,b):
 return min((action(R,a),action(C,b)) for R,C in Gtab)
def mask(xs, s):return sum(1<<i for i,x in enumerate(xs) if x==s)
moves=[]
for idx,(g,rs,cs) in enumerate(P):
 dr,dc=mask(rs,-1),mask(cs,-1)
 moves.append((idx,tables(g[:32],32),tables(g[32:],30),dr,mask(rs,1),dc,mask(cs,1)))
def search(cap=12):
 Sfull=(1<<32)-1,(1<<30)-1
 E=[(0,Sfull)]
 dist={Sfull:0}
 history={}
 stats=Counter()
 best=100
 caps=Counter()
 candidates=[]
 while E:
  d,(a,b)=heappop(E)
  if dist[a,b]!=d:continue
  stats[d]+=1
  f=min(a.bit_count(),b.bit_count())
  if d+f<best:
   best=d+f
   print('best',best,'cost',d,'shape',(a.bit_count(),b.bit_count()),'state',(a,b),flush=True)
  if d>cap:break
  caps[d,f]+=1
  if d+f>11 and d<=10 and a.bit_count()<=10 and b.bit_count()<=10:
   candidates.append((d,a,b))
  for idx,R,C,dr,pr,dc,pc in moves:
   k=bool(a&dr and b&pc)+bool(a&pr and b&dc)
   if d+k>cap:continue
   t=((a&~dr)|action(R,a&dr),(b&~dc)|action(C,b&dc))
   if t==(a,b):continue
   u=canonical(*t)
   nd=d+k
   if nd<dist.get(u,100):
    dist[u]=nd;heappush(E,(nd,u));history[u]=((a,b),idx)
 print('stats',sorted(stats.items()),'fringe',sorted(caps.items()),flush=True)
 print('candidate small shapes',len(candidates),flush=True)
 Path(__file__).with_name('reflection_fringe.json').write_text(json.dumps({'best':best,'candidates':candidates,'states':len(dist),'all':[[d,a,b] for (a,b),d in sorted(dist.items(),key=lambda t:t[1])]})+'\n')
if __name__=='__main__':search()

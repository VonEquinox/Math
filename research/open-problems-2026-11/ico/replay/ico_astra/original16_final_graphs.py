"""Certified 2x4 seed, reduced only by real target symmetries; retain 4! context orders. Predetermine a high-incidence two-neighbor closure program for each graph."""
from pathlib import Path
from nine_four_split_stress import group,h
from itertools import combinations,permutations
from functools import lru_cache
from collections import Counter
import json
def start():
 G=group();V=json.loads((h.parent/'ico_mining/ico_exact.json').read_text())['vertices'];f=iter((h/'eight_all_external_poles.dat').read_text().splitlines());n,m=map(int,next(f).split());D=set()
 for k in range(n):
  a=list(map(int,next(f).split()));P=a[5:]
  for M in a[3:5]:
   d=[(i,v)for i,v in enumerate(P)if v>=0 and M>>i&1];D.update(combinations(d,4))
 N=len(D);R=[]
 while D:
  e=min(D);orb={tuple(sorted((g[i],g[j])for i,j in e))for g in G};assert orb<=D;D-=orb;R+=list(permutations(e))
 (h/'original16_native_seeds.dat').write_text(' '.join(str(a)for p in V for k in p for a in k)+'\n'+str(len(R))+'\n'+'\n'.join(' '.join(str(u)for q in l for u in q)for l in R)+'\n');print('literal 2x4 directed contact sets',N,'physical group orbits',len(R)//24,'root orderings after true group sym only',len(R),flush=True)
def program(p,q,cols):
 cost=();best=None;R=[[int(cols[j]>>i&1)for j in range(q)]for i in range(p)]
 for tr in range(2):
  X=R if not tr else list(zip(*R));nr=len(X);nc=len(X[0])
  @lru_cache(None)
  def dp(sr,sc):
   opts=[]
   for d,limit,mask in [(0,nr,sr),(1,nc,sc)]:
    for j in range(limit):
     if mask>>j&1:continue
     hh=sum(X[j][t] if not d else X[t][j]for t in range(nc if not d else nr)if (sc if not d else sr)>>t&1)
     if hh>=2:
      a,tail=dp(sr|(0 if d else 1<<j),sc|(1<<j if d else 0));opts.append(((a[0]+1,a[1]+hh,(hh,)+a[2]),((d,j),)+tail))
   if not opts:return (0,0,()),()
   return max(opts)
  for a,b in combinations(range(nr),2):
   for C in combinations([i for i in range(nc)if X[a][i]and X[b][i]],4):
    cp,tail=dp((1<<a)|(1<<b),sum(1<<j for j in C))
    if cost and cp<=cost:continue
    cost=cp;rs=[a,b];cs=list(C);steps=[]
    for side,j in tail:
     opp=rs if side else cs;mask=sum(1<<t for t,k in enumerate(opp)if(X[k][j]if side else X[j][k]));steps.append((side,mask));(cs if side else rs).append(j)
    best=(tr,steps,len(rs),len(cs),rs+[i for i in range(nr)if i not in rs],cs+[i for i in range(nc)if i not in cs])
 assert best is not None,(p,q,cols);return cost,best
def all_graph():
 shapes=[];hist=Counter()
 for f in sorted(h.glob('original16_graph_*.dat')):
  for l in f.read_text().splitlines():
   p,q,*c=map(int,l.split());w,b=program(p,q,c);tr,steps,rr,cc,rs,cs=b;R=[[int(c[j]>>i&1)for j in range(q)]for i in range(p)];X=list(zip(*R))if tr else R;cm=[sum(1<<i for i,a in enumerate(rs)if X[a][b])for b in cs];shapes.append((p,q,c,steps,len(rs),len(cs),cm));hist[p,q,p+q-rr-cc]+=1
 print('source start K2,4 reachable all/except n unidentified source slots histogram',dict(sorted(hist.items())),flush=True)
 (h/'original16_native_programs.dat').write_text('\n'.join(' '.join(map(str,[i,p,q,len(steps),*[v for a in steps for v in a]]))for i,(p,q,c,steps,nr,nc,cm)in enumerate(shapes))+'\n')
 (h/'original16_native_adj.dat').write_text('\n'.join(' '.join(map(str,[i,nr,nc,*cm]))for i,(p,q,c,steps,nr,nc,cm)in enumerate(shapes))+'\n')
if __name__=='__main__':all_graph()

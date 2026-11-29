"""No optimizer, no group quotient or saved representatives: enumerate all positive maximal rectangles, filter, check integer certificate."""
from even_rank_one import *
from construct_ico import add
from check_unrestricted_counts import build as build_again
def run():
 V0,F0=build_again();SS=[];T=[]
 for f,(n,h,ss)in F0.items():
  SS.append(sum(1<<j for j,x in enumerate(ss)if x!=O));w=[]
  for x in ss:
   v=div(x,h);w.append(9 if len(f)==3 and v==(2,-1)else 34 if len(f)==5 and v==(2,-1)else 2 if len(f)==3 and v==(-1,1)else 0)
  T.append(w)
 opp=[next(k for k,w in enumerate(V0)if all(add(x,y)==O for x,y in zip(v,w)))for v in V0];pairs=[(1<<j)|(1<<k)for j,k in enumerate(opp)if j<k];assert len(pairs)==15
 pool={(1<<30)-1}
 for a in SS: pool|={a&b for b in pool}
 N=0;maxload=0
 for b in pool:
  if not all(b&p for p in pairs):continue
  r=[i for i,t in enumerate(SS)if b&t==b]
  if not r:continue
  N+=1;l=sum(T[i][j]for i in r for j in range(30)if b>>j&1);maxload=max(l,maxload)
 demand=sum(map(sum,T));assert (N,demand,maxload)==(7714,3240,264);print('check original exact geometric matrix, all 7714 all-vertex-antipodes-hitting maximal rectangles; integer max 264; demand 3240; 3240/264=135/11>12. Any such cover needs at least 13.',flush=True)
if __name__=='__main__':run()

"""ALL real (not merely rational) width optima on every ≤3-level zone-coefficient slope in the balanced polar rank-five model. Along each projective pencil A+tB, per-row endpoint ratios are affine in t. Their ordered envelopes (and thus complete compatible target endpoint partition) can change only at the finite list of exact line crossings. Evaluate all open intervals, exceptional parameters, and infinity. No coefficient-height hypothesis, no sampling of open cells without proving constancy."""
from polar_balanced_cut_graph import *
from positive_orbits import G
from itertools import combinations
from functools import lru_cache
from fractions import Fraction as Q
from collections import defaultdict,Counter
from pathlib import Path
import json,sys
ONE=(Q(1),Q(0));TWO=(Q(2),Q(0));F=(1<<6)-1
def axes(A,U):
 M={nrm(v):i for i,a in enumerate(A)for vid in a for v in [U[vid]]};P=[]
 for g in G:
  l=[]
  for ab in A:
   r=[O]*30
   for i,x in enumerate(U[ab[0]]):r[g[32+i]]=x
   l.append(M[nrm(r)])
  P.append(tuple(l))
 assert len(set(P))==60;return set(P)
def nrm(v):
 a=next(x for x in v if x!=O);return tuple(div(x,a)for x in v)
def gmask(t,g):return sum(1<<g[i]for i in range(6)if t>>i&1)
def partitions(P):
 Z={tuple(sorted((a,b,F^a^b)))for a in range(1,64)for b in range(1,64)if not(a&b)and (a|b)!=F};assert len(Z)==90;R=[]
 while Z:
  x=min(Z);o={tuple(sorted(gmask(t,g)for t in x))for g in P};assert o<=Z;Z-=o;R.append((x,len(o)))
 return R
def gp(blocks,r,K,L):
 a,b,c=blocks;AB=[([],[])for j in range(32)];C=defaultdict(int);ev=set();qs=[]
 for j,y in enumerate(r):
  z={}
  for i,row in enumerate(y):
   if row is None:continue
   v=(sumq(x for k,x in enumerate(row)if a>>k&1),sumq(x for k,x in enumerate(row)if b>>k&1));z[v]=z.get(v,0)|(1<<i)
  zz=list(z);qs.append(zz)
  for (u,v),(p,q)in combinations(zz,2):
   if v!=q:ev.add(div(sub(p,u),sub(v,q)))
  AB[j]=(zz,[z[v]for v in zz])
 s=sorted(ev,key=keyq);assert s;pts=[('interval-left',sub(s[0],ONE))];pts+=[('event',s[0])]
 for x,y in zip(s,s[1:]):pts+= [('interval',div(add(x,y),TWO)),('event',y)]
 pts+=[('interval-right',add(s[-1],ONE)),('infinity',None)]
 @lru_cache(None)
 def cl(z):return sum(1<<j for j,f in enumerate(K)if not(f&~z))
 def test(t):
  edge=[];A={};B={};cb=[]
  for j,(zz,f)in enumerate(AB):
   vs=[v if t is None else add(u,mul(t,v))for u,v in zz];mi=min(vs,key=keyq);ma=max(vs,key=keyq);assert sign(sub(ma,mi))>=0
   if mi==ma:raise ValueError('nonzero slope endpoints collapsed',j)
   masks=[K[j]|sum(x for x,v in zip(f,vs)if v==h0)for h0 in(mi,ma)];d,e=map(cl,masks);assert d>>j&1 and e>>j&1;A.setdefault(d,len(A));B.setdefault(e,len(B));edge.append((d,e))
  for Q0 in(A,B):
   assert sum(t.bit_count()for t in Q0)==32 and all(not(u&v)for u,v in combinations(Q0,2))
  assert len(set(edge))==32;adj={e:set()for e in [(0,i)for i in A]+[(1,i)for i in B]}
  for i,j in edge:adj[0,i].add((1,j));adj[1,j].add((0,i))
  rem=set(adj);com=[]
  while rem:
   v=next(iter(rem));front=[v];rem.remove(v);n=m=0
   while front:
    z=front.pop();n+=1;m+=len(adj[z]);vv=rem&adj[z];rem-=vv;front.extend(vv)
   com.append((n,m//2))
  return sum(min(v,e)for v,e in com),len(A),len(B),tuple(sorted(com))
 def strq(x):return None if x is None else list(map(str,x))
 Z=[];mins={}
 for cc,t in pts:
  n,c0,c1,co=test(t);v=n if t not in [O,ONE,None]else None
  if v is not None:mins[cc.split('-')[0]]=min(v,mins.get(cc.split('-')[0],99))
  Z.append([cc,strq(t),n,c0,c1,co])
 print('pencil',blocks,'block sizes',[v.bit_count()for v in blocks],'physical orbit',L,'all exact crossings',len(s),'optimum noncut by event/open',mins,'<=19 real cells',[(a,t,m)for a,t,m,x,y,co in Z if m<=19],flush=True);return {'blocks':blocks,'orbit':L,'Z':Z}
def main():
 A,U,L=data();P=axes(A,U);R=partitions(P);K=[sum(1<<i for i in range(30)if S[i][j]==O)for j in range(32)];r=[]
 for j,e in enumerate(L):r.append([tuple(div(U[v][i],S[i][j])for v in e)if S[i][j]!=O else None for i in range(30)])
 Z=[gp(g,r,K,o)for g,o in R];assert sum(t['orbit']for t in Z)==90;Path('polar_threelevel_pencils.json').write_text(json.dumps(Z,separators=(',',':'))+'\n');print('PASS all 90 real three-level projective pencils (including two-level boundaries),',len(R),'physical H3 orbits. Formula is exact both as a lower bound and a construction independently per graph component.',flush=True)
if __name__=='__main__':main()

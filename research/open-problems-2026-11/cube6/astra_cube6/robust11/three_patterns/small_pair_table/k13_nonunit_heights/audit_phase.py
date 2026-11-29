"""Second outer method: don't use L,U eliminations. Take all seven genuine integral row counts and measure all three physical layers. Check multiplicity, fixed plane & mark stabilizer, every original exact lower output."""
import json,sys
from pathlib import Path
from itertools import combinations,combinations_with_replacement as cw,permutations
from collections import Counter,defaultdict
X=Path(sys.argv[1]).resolve();k,m=map(int,sys.argv[2:4]);geom=Path(sys.argv[4]);R=60*m-145*k;Hgoal=int(sys.argv[5]);phase=int(sys.argv[6]);assert 0<=R-2*Hgoal<24
J=json.loads((X/'all.json').read_text());V=tuple(q for q in range(128)if 1<=q.bit_count()<=3);gs=list(a+b for a in permutations(range(2))for b in permutations(range(2,7)));cats=set()
for l in geom.read_text().splitlines():
 d,*x,mask=map(int,l.split());cats.add((d,tuple(sorted(x+[2*d-sum(x)]))))
assert len(cats)==243
def hit(d,c,s):return int(sum(c[j]for j in range(7)if s>>j&1)==d)
def measured(d,c):
 hitlist=[s for s in V if hit(d,c,s)];return tuple(sum(s.bit_count()==q for s in hitlist)for q in (1,2,3))
U={};
for C in cw(range(7),5):
 b=tuple(C.count(j)for j in range(7));t=tuple(sorted((e for e in b if e),reverse=True))
 if t not in U:U[t]=measured(1,tuple(1-e for e in b))
U=[U[s]for s in sorted(U,reverse=True)];assert U==[(6,0,0),(5,5,0),(5,0,10),(4,8,4),(4,4,12),(3,9,12),(2,10,20)]
Z=[(0,(),0,0,0,0,0,0)];group_sizes=Counter()
for d,x in cats:
 S,P,T=measured(d,x);cost=60-10*S-2*P-T
 if not cost or cost>R-2*Hgoal:continue
 for a in set(combinations(x,2)):
  b=list(x)
  for j in a:b.remove(j)
  c=tuple(a)+tuple(b);H=hit(d,c,3);gamma=sum(hit(d,c,3|1<<j)-hit(d,c,1<<j)for j in range(2,7));Z.append((d,c,cost,S,P,T,H,gamma));group_sizes[cost]+=len({tuple(c[i]for i in g)for g in gs})
ind={}
for nn in(0,1):
 M=m-nn;H=defaultdict(set)
 def rec(a,rem,s=0,w=0,t=0):
  j=len(a)
  if j==6:
   f=a+(rem,);S=s+U[j][0]*rem
   if 7*k-8<=S<=7*k+3:H[S].add((f[0],f[1],f[2],f[4],w+U[j][1]*rem,t+U[j][2]*rem))
   return
  for u in range(rem+1):
   sn=s+U[j][0]*u
   if sn+2*(rem-u)>7*k+3 or sn+U[j+1][0]*(rem-u)<7*k-8:continue
   rec(a+(u,),rem-u,sn,w+U[j][1]*u,t+U[j][2]*u)
 rec((),M);ind[nn]=H
keys=set()
for dn,c,loss,z,w,t,h0,gamma in Z:
 if bool(dn)!=phase:continue
 G=[g for g in gs if not dn or tuple(c[i]for i in g)==c];nn=int(bool(dn))
 for h in (Hgoal,):
  if h<h0 or 2*h+loss>R:continue
  for ns in range((R-loss-2*h)//10+1):
   for ss in cw(range(7),ns):
    orbit={tuple(sorted(g[i]for i in ss))for g in G}
    if ss!=min(orbit):continue
    st=len(G)//len(orbit);allow=3*(h-h0)+gamma+sum(j>=2 for j in ss)
    for a,b,c32,e,w1,t1 in ind[nn][7*k+ns-z]:
     P=w1+w-20*k-h;T=t1+t-35*k
     if min(P,T)<0 or 4*a+3*b>allow:continue
     assert 10*ns+2*P+T+2*h+loss==R
     keys.add((dn,c,h,ss,a,b,c32,e,P,T,st))
js={};Q=[0]*7
for i,q in enumerate(J):
 cfg,a,b,c32,e,P,T,h,G,R,loss,s=q;
 if h!=Hgoal or bool(R[0])!=phase:continue
 dn,c=R;key=dn,tuple(c),h,tuple(s),a,b,c32,e,P,T,G;assert key not in js;js[key]=i
 rr=json.loads((X/f'{i}.done').read_text());assert rr[:5]==[i,cfg,R,s,loss]and len(rr)==8;hi=rr[5];low=rr[6].split();assert hi[:5]==[h,a+b+c32,e,P,T]and low[:7]==['COMPLETE',str(h),'range','0',str(hi[-1]),'labels',str(hi[-2])]and low[-3:]==['native','systems','zero']and len(rr[-1])==64
 Q=[x+y for x,y in zip(Q,[1,hi[-1],hi[-2]]+[int(low[low.index(s)+1])for s in('marks','upper','terminal','nodes')])]
assert keys==set(js),(len(keys),len(js),next(iter(keys-set(js)),None),next(iter(set(js)-keys),None));print(k,m,'PASS all 7-class native layer signatures independently equal solver stream; original upper/lower exhaustive branch totals:',Q,'eligible fixed reals',len(Z)-1,group_sizes)

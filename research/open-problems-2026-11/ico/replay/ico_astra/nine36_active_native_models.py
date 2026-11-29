"""Compute actual rank-three metric/gauge and Gale projections FOR THE MARKS THAT REALLY FAIL. A source may have 6 available normal groups but only 4 occur in a status. Unmarked available triangles never assigned nonzero amplitudes. Unknown dual signs give no false fixed cross ratio. Feeds projectively fixed capacities, independent 4D subsets, and rank-two Gale tests."""
from native_k6_dual_sign_atlas import bounds,sign_num
from k6_metric_models import rep
from pathlib import Path
from itertools import combinations
from collections import Counter
import json,sys
p=Path(__file__).resolve().parent;t=p/'nine_true_top';HH=int(sys.argv[1]);R={int(q[0]):q for l in(p/'nine_allpure/byN/n36.dat').open()if(q:=l.split())and int(q[6])==HH};U=set(json.load((t/'pending36_final.json').open()))&R.keys();orig={int(j):v for j,v in json.load((t/'exactstatus36_virtual.json').open()).items()if int(j)in U};X={i:row for i,f,n,ng,*row in json.load((t/'run36.json').open())if i in U};needed={int(R[i][1])for i in U};sg={i:list(map(int,l.split()[2:]))for i,l in enumerate((p/'nine_one_opp/rankcharts.dat').open())if i in needed};jobs={};mods={};hist=Counter();num=0
for i in sorted(U):
 v=X[i];C=list(map(int,v[0].split()[2:38]));side=list(map(int,v[-1].split()));gg=list(map(int,v[-2].split()));o=bounds(sign_num(sg[int(R[i][1])],R[i]),C,side,gg[:11],gg[11:]);jobs[i]={}
 if o is None:continue
 m,n0,hist0,vs,E,mark,ori=o;td={tuple(q):z for q,z in E};seen={}
 for F in orig[i]:
  A=tuple(sorted({mark[j]for j in range(HH)if F>>j&1}))
  if A not in seen:
   all0=all(td[q]in(1,2,4)for q in combinations(A,3));direct=rep(A,td)if all0 else None;ds=[direct]if direct is not None else[P for u in combinations(A,4)if all(td[q]in(1,2,4)for q in combinations(u,3))and(P:=rep(u,td))is not None][:8]
   if not ds:ds=[{}]
   Q=[[d.get(x,(0,0,0))for x in mark]for d in ds];metric=f'{len(Q)} {HH} '+' '.join(str(z)for q in Q for v0 in q for z in v0);active=sorted(A);gs=[0]*HH;dg=[0];nm=1;gale_ok=False
   if len(A)==5 and all0 and any(td[q]!=2 for q in combinations(A,3)):
    pb=lambda a,b:td[tuple(x for x in A if x not in(a,b))]!=2
    act=[x for x in A if any(pb(x,y)for y in A if y!=x)]
    if len(act)==5:
     cl=[];dg=[]
     for x in A:
      q=next((j for j,r in enumerate(cl)if not pb(r,x)),None)
      if q is None:q=len(cl);cl.append(x)
      dg.append(q)
     gs=[A.index(u)if u in A else 0 for u in mark];nm=5;gale_ok=True
   gale=f'{nm} {HH} '+' '.join(map(str,gs+dg));key=metric+'\n'+gale
   if key not in mods:mods[key]=len(mods)
   seen[A]=mods[key],(len(A),direct is not None,any(ds),gale_ok)
  mid,tag=seen[A];jobs[i][F]=mid;hist[tag]+=1
 num+=1
out={'model':list(mods),'jobs':jobs};(t/f'activeModel36h{HH}.json').write_text(json.dumps(out,separators=(',',':')));print('active exact coordinate/Gale 9-direction true-status atlas N36 h=',HH,'physical records',num,'statuses',sum(map(len,jobs.values())),'metric-and-Gale input alternatives',len(mods),dict(hist),flush=True)

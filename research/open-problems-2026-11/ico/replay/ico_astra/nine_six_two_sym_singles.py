"""Real 4+2+2+1+1+1 with one light pair per true double. Extract all square plus two labelled pairs up to actual target isometry before enumerating the three genuine singleton marks. Exact K-five stress on each of the doubled axes. Support sets and duplicated signs shared in the subsequent second-stage code."""
from nine_six_square_2211 import h,group
from itertools import combinations
from verify_nine_square2211 import ranks
import json
O=h/'nine_intersect'
def go():
 G=group();it=iter((h/'eight_all_external_poles.dat').open());n,_=map(int,next(it).split());P=[list(map(int,next(it).split()))for _ in range(n)];seen=set();R=[]
 def norm(s,a,b,g):
  v=tuple(sorted(g[i]for i in s));t=sorted(tuple(sorted(g[i]for i in u))for u in (a,b));return v,*t
 for row in it:
  ia,ib,_,sq,_=map(int,row.split());A,B=P[ia][5:],P[ib][5:]
  if not sq:continue
  Q=set();aa=[(i,j)for i,j in enumerate(A)if i<j];bb=[(i,j)for i,j in enumerate(B)if i<j]
  for i in range(30):
   a=A[i];b=B[i]
   if a<0 or b<0 or a==b or B[a]<0 or B[a]!=A[b] or len({i,a,b,B[a]})<4:continue
   Q.add(tuple(sorted((i,a,b,B[a]))))
  for q in Q:
   X=set(q)
   for a in aa:
    if set(a)&X:continue
    for b in bb:
     if set(b)&(X|set(a)):continue
     t=norm(q,a,b,range(30))
     if t in seen:continue
     tt={norm(q,a,b,g)for g in G};seen|=tt;R.append(min(tt))
 K=ranks();print('old marked physical square and two true chord pairs, without singletons',len(seen),len(R),flush=True)
 H=[];npre=0
 for q,a,b in sorted(R):
  stab=[g for g in G if norm(q,a,b,g)==(q,a,b)];Z=set();U=[i for i in range(30)if i not in (*q,*a,*b)]
  for s in combinations(U,3):
   if s in Z or not K[tuple(sorted((*a,*s)))]or not K[tuple(sorted((*b,*s)))]:continue
   z={tuple(sorted(g[i]for i in s))for g in stab};Z|=z;H.append([q,a,b,min(z)])
  npre+=len(Z)
 print('PASS true 4+1pair/1pair+3single physical independent native five-stress, marked base',len(R),'after two-axis stresses raw/stabilizer',npre,len(H),flush=True);(O/'square22split_native.json').write_text(json.dumps(H,separators=(',',':'))+'\n')
if __name__=='__main__':go()

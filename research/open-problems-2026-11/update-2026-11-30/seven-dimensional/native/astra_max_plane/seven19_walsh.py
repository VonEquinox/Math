"""Sharp layer and joint-complement Walsh filters for the exact-seven on 127 native cuts. These are necessary conditions until every branch is closed."""
from seven19_layers import signatures,solve
from verify_seven17_nocut import *
import sys
cutrow=(0,0,0,0,0,0,1,1)
def screen(p,H,Y):
 F={s:{tuple(v[1:])for v in vs}for s,vs in H.items()};keep=[]
 for ind,(counts,e)in enumerate(Y):
  v=[a for a,n in counts for j in range(n)];ev=e[1]+e[3];od=e[0]+e[2];E=sum(e);na=v.count(A0);nd=v.count(D0);X=na-nd;rr=[a for a in v if a not in(A0,D0)]
  ok=False
  for yy in product(*[{f8(x)for x in F[t]}for t in rr]):
   fs=[f8(A)]*na+[f8(D)]*nd+[f8(cutrow)]*p+list(yy)
   if sum(x[0]for x in fs)!=ev-od-7:continue
   L=sum(x[1]for x in fs);Hh=sum(x[2]for x in fs)
   if all(L+h-l<=ev and Hh+l-h>=-od for m,l,h in fs):ok=True;break
  if not ok:continue
  ok=False
  for yy in product(*[{tuple(sorted(ft(x),reverse=True))for x in F[t]}for t in rr]):
   vals=[sum(a)for a in zip(*yy)]if yy else [0]*70;best=0;S=0
   for j,h in enumerate(vals,1):
    S+=h
    if S>=j*(41-E):best=max(best,(S+j*(7+E))//48)
   if best>=X:ok=True;break
  if ok:keep.append((ind,rr,na,nd,e))
 print('after orientation-free',[(j,na,nd,e,len(rr))for j,rr,na,nd,e in keep],flush=True);return F,keep
if __name__=='__main__':
 p=int(sys.argv[1]);H=signatures();Y=[];solve(p,H,Y);F,K=screen(p,H,Y)

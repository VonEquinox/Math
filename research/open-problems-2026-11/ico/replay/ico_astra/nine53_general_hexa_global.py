"""Exact height-cone and (when necessary) integer capacitated cover test on the eight heavy native targets plus their forced light antipodal pair."""
from anchored_cube_ten_audit import *
from fractions import Fraction
from itertools import combinations
from collections import Counter
import sys
D=here/'nine_two_rich'
def targets():
 S,B,A,K=info();memo={};ans={};cls=Counter()
 for l in(D/'hexGeneral.dat').read_text().splitlines():
  ty,h,p=l.split();a=int(h)|int(p);T=tuple(i for i in range(30)if a>>i&1);d=min(tuple(sorted(g[32+j]for j in T))for g in G);s=False
  if d not in memo:
   rr=len(ref([K[j]for j in d])[0]);s=any(len(ref([K[j]for j in d if j!=i])[0])<rr for i in d);memo[d]=s
  if memo[d]:cls['coloop']+=1
  else:ans.setdefault(d,set()).add(ty);cls['cyclic']+=1
 print('all six-faced coupled orbits, distinct unmarked ten-failure sets',len(memo),'coupled coloop (repetitions allowed)',cls,'distinct noncoloop',len(ans),flush=True);return sorted(ans)
def run(k=0,step=1,limit=2000000):
 out=Counter();tot=0
 for i,d in enumerate(targets()):
  if i%step!=k:continue
  p=here/'gamma10_dd_certificates'/('_'.join(map(str,d))+'.json');Y,n,_=catalog(d,'/tmp/ico_gam_dd_rank');X=json.loads(p.read_text())if p.exists()else None
  if X:
   w=[(a,Q(b))for a,b in X['w']];q=audit(Y,w);assert q==Q(X['q'])and X['rays']==n and X['rects']==len(Y)
  else:
   w=weights(d,Y);q=audit(Y,w);p.write_text(json.dumps(dict(q=str(q),rays=n,rects=len(Y),w=[(i,str(a))for i,a in w]),separators=(',',':'))+'\n')
  status='WEIGHT' if q>11 else integer(10,list(d),limit,True) if q>10 else 'OPEN';out[status]+=1;tot+=1;print('heavy-mark set',i,' '.join(map(str,d)),'cost',q,'status',status,flush=True)
 print('PASS actual H3-coupled candidate gamma audit, shard',k,step,'counts',dict(out),'sum',tot,flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))

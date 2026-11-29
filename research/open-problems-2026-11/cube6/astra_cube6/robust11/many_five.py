from five_two import *
from lift_two import lift
import json,os
def enum(mark):
 st=[p for p in m.gm if sorted(p[s]for s in mark)==sorted(mark)];B=sum(W[s]for s in mark)-7;A=[v for v in W if v not in mark];seen=set();stats=collections.Counter()
 def ext(rem,i,q):
  if not rem:yield q;return
  for j in range(i,len(A)):
   v=A[j]
   if W[v]<=rem:yield from ext(rem-W[v],j,q+(v,))
 key=set()
 for q in ext(B,0,()):
  if q in seen:continue
  seen.update(tuple(sorted(p[v]for v in q))for p in st);tt=np.full(32,11,int);tt[0]=0
  for s in mark:tt[s]-=1
  for s in q:tt[s]+=1
  for co in g['cohorts'](tt,11,25,stats):
   ref=tuple(sorted(co))
   if ref in key:continue
   key.add(ref);yield tuple(tuple(map(int,m.b[i]))for i in co)
 print('complete five marked',mark,'raw labelled excess',len(seen),'distinct restricted covers',len(key),'stats',dict(stats),flush=True)
if __name__=='__main__':
 mode=sys.argv[1];mark=tuple(map(int,sys.argv[2:]));num=0;f=P/('5base-'+''.join(map(str,mark))+'.jsonl')
 if mode=='enum':
  with f.open('w')as o:
   for b in enum(mark):o.write(json.dumps(b)+'\n');num+=1;o.flush()
  print('complete wrote',num,flush=True)
 elif mode=='lift':
  for j,l in enumerate(f.read_text().splitlines()):
   B=json.loads(l)
   for t in range(6):
    out,res=lift(B,t,.25)
    if out:
     print('TRUE unrestricted 27 loss <=2',j,t,res,flush=True);(P/'two-lift-certificate.json').write_text(json.dumps(out));quit()
   if j%50==0:print('tested row',j,flush=True)

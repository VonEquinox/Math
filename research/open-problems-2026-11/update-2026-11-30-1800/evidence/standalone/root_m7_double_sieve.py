import json,collections,itertools,sys
F=json.load(open('/tmp/root_right_m7_atlas_prefilter.json')); allpr=collections.Counter();hist=collections.Counter();gone=[];pending=[]
for z in F:
 C=z['C'];D=z['R']['D'];v=z['R']['v']; n=len(C);d=n-32;off=0;b=[];ts=[]
 for x,y in zip(D,v):
  for g in [range(off,off+y),range(off+y,off+x)]:
   if len(g)>1:
    one=1<<g[0]
    b.append(one)
    if len(g)>=3:ts.append(sum(bool(c&one)for c in C)-d)
  off+=x
 q=max((sum(bool(c&a)and bool(c&t)for c in C)-d for a,t in itertools.combinations(b,2)),default=-100)
 n3=max(ts,default=-100)
 if q>4:gone.append(z['id'])
 else:pending.append(z['id'])
 hist[q]+=1
 allpr[n3]+=1
print(json.dumps(dict(hist=hist,triple=allpr,ruled=gone,pending=pending)))
print(len(F),len(gone),len(pending),dict(hist),dict(allpr),file=sys.stderr)

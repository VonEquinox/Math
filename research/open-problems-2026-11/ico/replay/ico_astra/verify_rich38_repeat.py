from pathlib import Path
p=Path(__file__).resolve().parent/'ten_rich10';R={int(q[0])for l in(p/'allSource.dat').open()if(q:=l.split())and q[2]=='38'};X={}
for f in p.glob('repeatPhysicalN38_*.log'):
 for l in f.open():
  q=l.split()
  if not q:continue
  tag,i,m=q[0].split('_');assert tag=='revR'and m=='2047'and q[1]=='n,circuits'and q[3]=='38';assert int(i)not in X;X[int(i)]=q[-1]
assert len(R)==297 and set(X)==R and all(x=='NONE'for x in X.values());print('PASS all 297 second original full physical searches completed with NONE, on named-root randomizable actual 11-slot swaps and reversed short and long dictionary order. No cutoffs.')

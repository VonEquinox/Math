"""Partial union audit: distinct genuine outer keys and terminal records. Do NOT treat missing, capped, or timed-out shapes as NO."""
from pathlib import Path
import sys,json
p=Path(__file__).resolve().parent;x=p.parent/'k13m32';J=json.loads((x/'all.json').read_text());U=p/'receipts';q=9
for phase in range(2):
 ids=[i for i,z in enumerate(J)if z[7]==q and bool(z[9][0])==phase];yes=[];both=[];missing=[]
 for i in ids:
  v=J[i];fs=[d/f'{i}.done' for d in (x,U)if (d/f'{i}.done').is_file()]
  if not fs:missing.append(i);continue
  for f in fs:
   rr=json.loads(f.read_text());cf,a,b,c,e,P,T,h,G,R,loss,ss=v;hv=rr[5];z=rr[6].split();assert rr[:5]==[i,cf,R,ss,loss] and hv[:5]==[h,a+b+c,e,P,T] and hv[-2]>=hv[-1];assert z[:7]==['COMPLETE','9','range','0',str(hv[-1]),'labels',str(hv[-2])] and z[-3:]==['native','systems','zero'] and len(rr[7])==64
  yes.append(i)
  if len(fs)==2:both.append(i);assert [json.loads(t.read_text())[5]for t in fs].count(json.loads(fs[0].read_text())[5])==2
 print('phase',phase,'original',sum((x/f'{i}.done').is_file()for i in ids),'secondary',sum((U/f'{i}.done').is_file()for i in ids),'overlap',len(both),'closed union',len(yes),'of',len(ids),'missing',missing)

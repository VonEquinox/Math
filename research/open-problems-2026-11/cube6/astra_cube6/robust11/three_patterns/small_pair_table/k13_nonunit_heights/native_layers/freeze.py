from pathlib import Path
from datetime import datetime,timezone
import subprocess,sys,json
p=Path(__file__).resolve().parent;print(datetime.now(timezone.utc),flush=True);subprocess.run([sys.executable,'-B',p/'ledger.py'],check=True);X=p.parent/'k13m32';J=json.loads((X/'all.json').read_text())
for h in (8,):
 for q in (0,1):
  matches=[i for i,v in enumerate(J)if v[7]==h and bool(v[9][0])==q];done=[]
  for i in matches:
   f=X/f'{i}.done'
   if not f.exists():continue
   a=json.loads(f.read_text());l=a[6].split();assert a[0]==i and l[:7]==['COMPLETE',str(h),'range','0',str(a[5][-1]),'labels',str(a[5][-2])] and l[-3:]==['native','systems','zero'];done.append(i)
  print('h',h,'mixed',q,len(done),'/',len(matches))
print('physical h>=6 file',list(p.parent.glob('positive-height*')),'global hard h upper9; native h5 attained')

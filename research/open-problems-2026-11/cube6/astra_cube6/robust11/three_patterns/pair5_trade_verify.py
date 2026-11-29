from pathlib import Path
import subprocess,json
p=Path(__file__).resolve().parent
for h in(3,1,0,6,7,8):
 z=p/f'pair5-unit-25-h{h}.json'
 if z.exists():continue
 for w in sorted(p.glob('pair5-unit-25-h*.json')):
  rows=json.loads(w.read_text())['rows'];src='\n'.join(' '.join(map(str,c))for c in rows);res=subprocess.run([str(p/'pair5_trades'),str(h)],input=src,capture_output=True,text=True)
  if res.returncode:continue
  rr=[list(map(int,l.split()))for l in res.stdout.splitlines()];N=[sum(sum(c[i]for i in range(5)if s>>i&1)==1 for c in rr)for s in range(32)];assert len(rr)==25 and all(sum(c)==2 for c in rr) and N[0]==0 and N[3]==h and min(v for s,v in enumerate(N)if s not in(0,3))>=11
  z.write_text(json.dumps({'dim':5,'q':3,'h':h,'rows':rr,'native_counts':N},indent=1)+'\n');print('five-dimensional legitimate 25 rows at h',h,flush=True);break

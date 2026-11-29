from pathlib import Path
import math,json,sys,subprocess
p=Path(__file__).resolve().parent;K=p.parent;N=K/'native_layers';jobs=[];ledger=json.loads((K/'k13m32/all.json').read_text());secs=float(sys.argv[1]);Z=21
for f in (p/'small21.jobs').read_text().splitlines():
 l=f.split();i,d=map(int,l[0].split('-'));k,h,a,b,c,aa,e,y,z=map(int,l[1:]);T=ledger[i][6];W=T+e+d
 # Fitting more D/E into one high-entropy root dominates raw root count.
 score=10**((W-8)/5)*(math.comb(34+max(0,y-5),max(0,y-5))+.1)*math.comb(W,e)*math.comb(W-e,d)**.55*(a+c+1)
 jobs.append((score,f,l[0]))
cache=set()
for f in list(N.glob('*.log'))+list(p.glob('*free.log'))+[p/'reverse15-uncounted.log',p/'mixed-paces.log']:
 if f.exists():
  for l in f.read_text().splitlines():
   if l.startswith('COMPLETE ')and ' NO P 'in l:cache.add(l.split()[1])
for _,l,nm in sorted(jobs):
 if nm in cache:continue
 (p/'pace-current.jobs').write_text(l+'\n')
 try:r=subprocess.run(['/tmp/euler-tri-joint',p/'pace-current.jobs',N/'ternary_parity.txt',p/'native1-cap21.log'],capture_output=True,text=True,timeout=secs)
 except subprocess.TimeoutExpired:continue
 assert r.returncode==0,r.stderr;print(r.stdout.rstrip(),flush=True)
 if 'TRUE 'in r.stdout:break

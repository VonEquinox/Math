"""Exact independent price-root lanes. The raw canonical colour-orbit identity is SHA256 of its actual full ternary triple list; a leaf never implies a claim outside that root and all its lifts."""
from pathlib import Path
import json,hashlib,sys,time,tempfile,math,subprocess,concurrent.futures,os
p=Path(__file__).resolve().parent;n=p.parent/'native_layers';ru=[l for l in(p/'native1-cap27.log').read_text().splitlines()if l.startswith('leaf ')];ts={l.split()[0]:tuple(map(int,l.split()[1:]))for l in(p/'degrees-wide.jobs').read_text().splitlines()};selectedids=sys.argv[1].split(',');modes={'flip':('/tmp/euler-price-e-flip',1),'qlut':('/tmp/euler-tri-qlut',1),'priced':('/tmp/euler-ternary-priced',0),'revzero':('/tmp/euler-reverse-zero',0),'signedY':('/tmp/euler-signedY',1),'port':('/tmp/euler-port-finish',1),'track41':('/tmp/euler-track41',1),'tightzero':('/tmp/euler-tight-zero',0),'ownerfirst':('/tmp/euler-owner-first',0),'dict':('/tmp/euler-port-dictionary',0),'degreemeet':('/tmp/euler-degree-meet',1)};prefix=sys.argv[2];mode=sys.argv[3];secs=[float(v)for v in sys.argv[4].split(',')];threads=int(sys.argv[5]);out=p/f'root-lanes-{prefix}.jsonl'
def subset(id):
 k,h,a,b,c,d,e,y,z=ts[id];P=5*b+8*d+4*e+9*y+10*z-(20*k+h);T=10*c+4*d+12*e+12*y+20*z-35*k;W=T+d+e
 for rr in ru:
  mass=int(rr.split()[1]);r=W-mass
  if r<0 or r%3:continue
  hsh=hashlib.sha256(rr.encode()).hexdigest();yield (id,hsh,r//3,rr,ts[id],P,T,W)
def all_targets():
 return [j for id in selectedids for j in subset(id)]
def known():
 z=set()
 for f in p.glob('root-lanes-*.jsonl'):
  for l in f.read_text().splitlines():
   try:r=json.loads(l)
   except json.JSONDecodeError:continue
   if r['verdict']=='NO':z.add((r['outer'],r['root']))
 return z
def check(j,t,mode):
 i,key,l,raw,pars,P,T,W=j;exe,parity=modes[mode];name='r'+i.replace('-','x')+'v'+key[:15]
 with tempfile.TemporaryDirectory(dir='/tmp')as td:
  td=Path(td);rt=td/'root';rt.write_text(raw+'\nSUMMARY 7 k 1 cap 27 single specified orbit; all integer lifts free\n');config=td/'in';config.write_text(' '.join(map(str,[name,*pars]))+'\n');args=[exe,config]+([n/'ternary_parity.txt']if parity else[])+[rt]
  try:s=subprocess.run(args,text=True,capture_output=True,timeout=t)
  except subprocess.TimeoutExpired:return None
  assert s.returncode==0,(i,key,s.stderr);fin=s.stdout.strip().splitlines()[-1].split();assert fin[:2]==['COMPLETE',name]and fin[3:8]==['P',str(P),'T',str(T),'frames']and int(fin[8])==2,(s.stdout,raw);ver=fin[2];assert ver in('NO','YES');assert ver!='NO'or fin[-2:]==['orientations','0'];row={'outer':i,'root':key,'W':W,'mass':W-3*l,'method':mode,'verdict':ver,'line':' '.join(fin)}
  if ver=='YES':row['genuine']=s.stdout
  return row
if __name__=='__main__':
 X=all_targets()
 for ct,t in enumerate(secs):
  K=known();jobs=[j for j in X if j[:2]not in K];jobs.sort(key=lambda j:(j[2],selectedids.index(j[0]),j[1]));print('cost',t,'left',len(jobs),'full',len(X),flush=True)
  with concurrent.futures.ThreadPoolExecutor(max_workers=threads)as pool:
   for r in pool.map(lambda j:check(j,t,mode),jobs):
    if r is None:continue
    with out.open('a')as f:f.write(json.dumps(r,separators=(',',':'))+'\n')
    if r['verdict']=='YES':print(r,flush=True);raise SystemExit()

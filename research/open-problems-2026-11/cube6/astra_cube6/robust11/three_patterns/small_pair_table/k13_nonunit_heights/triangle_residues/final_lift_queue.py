from pathlib import Path
import sys,json,random,concurrent.futures
import stream_839 as s
r=s.r;L=s.L;p=r.p;T=r.all_targets();sec=r.secs
for t in sec:
 known=r.known();oks=L.ready();paths=[]
 for j in T:
  o,h,v,raw,par,P,tr,W=j
  if (o,h)in known:continue
  pool=list(L.lifts(raw,v));no=[(o,hash,0,f,par,P,tr,W,{'residue':h,'additions':list(e),'lift_orbit':m})for hash,f,e,m in pool if(o,h,hash)not in oks]
  if not no:continue
  ri={'outer':o,'root':h,'extra':v,'all':len(pool),'remaining':len(no),'raw':raw};print('CURRENT',json.dumps(ri,separators=(',',':')),flush=True);paths.extend(no)
 paths.sort(key=lambda j:(j[0],sum(j[8]['additions']),j[1]));print('run',t,'remaining marked lifts',len(paths),flush=True)
 with concurrent.futures.ThreadPoolExecutor(max_workers=r.threads)as e:
  for row in e.map(lambda z:s.go(z,t),paths):
   if row is None:continue
   with (p/('lift-lanes-'+r.prefix+'.jsonl')).open('a')as f:f.write(json.dumps(row,separators=(',',':'))+'\n')
   if row['verdict']=='YES':print(row,flush=True);raise SystemExit

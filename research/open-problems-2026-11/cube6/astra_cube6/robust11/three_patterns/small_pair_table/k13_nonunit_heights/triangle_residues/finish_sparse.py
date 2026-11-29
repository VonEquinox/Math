import sys,json,concurrent.futures,random
import stream_839 as s
r=s.r;L=s.L;p=r.p;X=r.all_targets();which=sys.argv[7]if len(sys.argv)>7 else'root'
for t in r.secs:
 old=r.known();B=L.ready();jobs=[]
 for j in X:
  o,h,d,raw,pars,P,T,W=j
  if j[:2]in old:continue
  if d==0 and which=='root':jobs.append(j)
  if d>0 and which=='lift':
   z=list(L.lifts(raw,d));need=[(o,q,0,rs,pars,P,T,W,{'residue':h,'additions':list(add),'lift_orbit':v})for q,rs,add,v in z if(o,h,q)not in B]; 
   if len(need)<=max(20,len(z)//3):jobs.extend(need)
 print('max',t,'qualifying missing',len(jobs),flush=True);f=p/(which+'-lanes-'+r.prefix+'.jsonl')
 with concurrent.futures.ThreadPoolExecutor(max_workers=r.threads)as ex:
  for row in ex.map(lambda j:s.go(j,t),jobs):
   if row is None:continue
   with f.open('a')as dst:dst.write(json.dumps(row,separators=(',',':'))+'\n')
   if row['verdict']=='YES':print(row,flush=True);raise SystemExit()

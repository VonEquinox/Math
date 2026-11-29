"""The persistent native executable amortizes row indexing across independent label roots. Timeout records no result."""
import sys,json,time,threading,subprocess,selectors,os,tempfile,random,collections
from pathlib import Path
import root_lanes as r,lift_lanes as L
from concurrent.futures import ThreadPoolExecutor
p=r.p; exe=sys.argv[6];tag=sys.argv[7]if len(sys.argv)>7 else'root';ZZ=threading.local()
def stop():
 a=getattr(ZZ,'child',None)
 if a is not None:
  if a.poll() is None:a.kill()
  a.communicate();ZZ.child=None
def line(t):
 if '\n'in ZZ.buf:
  a,ZZ.buf=ZZ.buf.split('\n',1);return a+'\n'
 start=time.monotonic()
 while True:
  left=t-(time.monotonic()-start)
  if left<=0:return ''
  sel=selectors.DefaultSelector();sel.register(ZZ.child.stdout,selectors.EVENT_READ);g=sel.select(left);sel.close()
  if not g:return ''
  x=os.read(ZZ.child.stdout.fileno(),65536)
  if not x:return ''
  ZZ.buf+=x.decode()
  if '\n'in ZZ.buf:
   a,ZZ.buf=ZZ.buf.split('\n',1);return a+'\n'
def go(j,t):
 if not getattr(ZZ,'child',None):
  ZZ.child=subprocess.Popen([exe],stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,text=True,bufsize=1)
  ZZ.buf='';assert line(90).strip()=='READY OWNERSTREAM'
 i,key,l,raw,pars,P,T,W=j[:8];name='r'+i.replace('-','x')+'v'+key[:15];ZZ.child.stdin.write(' '.join(map(str,[name,*pars,*L.parse(raw)]))+'\n');ZZ.child.stdin.flush();lines=[];start=time.monotonic()
 while 1:
  left=t-(time.monotonic()-start)
  out=line(left)if left>0 else''
  if not out:stop();return None
  if out.startswith('TRUE '):lines.append(out);continue
  ss=out.strip().split()
  assert ss[:2]==['COMPLETE',name]and ss[2]in('YES','NO')and ss[3:8]==['P',str(P),'T',str(T),'frames']and ss[8]=='2'and(ss[2]!='NO'or ss[-2:]==['orientations','0']),out
  result={'outer':i,'root':key,'W':W,'mass':W-3*l,'method':r.mode,'verdict':ss[2],'line':' '.join(ss)}
  if ss[2]=='YES':result['genuine']=''.join(lines)+out
  if len(j)>8:result.update(j[8])
  return result
if __name__=='__main__':
 assert r.mode in ('ownerfirst','track41','ownergeneral','fastjoin','degreemeet','leanprice','indexprice','ylateprice','mobiusprice','starline','jointmark','n41fixed','atomhall','rareprice','maskedrare','switching','raregraph','ufmatching','marksm5','walshphysical','walshsplit','walshaddress')and ('PASS '+r.mode+' recovered real witness')in(p/(r.mode+'-controls.log')).read_text()
 tar=r.all_targets()
 if tag=='lift':
  k=r.known();all=[]
  for j in tar:
   i,key,l,raw,pars,P,T,W=j
   if not l or j[:2]in k:continue
   for h,rr,add,v in L.lifts(raw,l):all.append((i,h,0,rr,pars,P,T,W,{'residue':key,'additions':list(add),'lift_orbit':v}))
 else:all=tar
 file=p/(('lift'if tag=='lift'else'root')+'-lanes-'+r.prefix+'.jsonl');rng=random.Random(r.prefix)
 for t in r.secs:
  if tag=='lift':
   known=L.ready();rd=r.known();jobs=[j for j in all if(j[0],j[8]['residue'],j[1])not in known and(j[0],j[8]['residue'])not in rd]
  else:
   K=r.known();jobs=[j for j in all if j[:2]not in K]
  rng.shuffle(jobs);jobs.sort(key=lambda j:(j[2],r.selectedids.index(j[0])));print('root bus mode',tag,'seconds',t,'raw jobs',len(jobs),flush=True)
  with ThreadPoolExecutor(max_workers=r.threads)as ex:
   for j in ex.map(lambda v:go(v,t),jobs):
    if j is not None:
     with file.open('a')as f:f.write(json.dumps(j,separators=(',',':'))+'\n')
     if j['verdict']=='YES':print(j,flush=True);raise SystemExit

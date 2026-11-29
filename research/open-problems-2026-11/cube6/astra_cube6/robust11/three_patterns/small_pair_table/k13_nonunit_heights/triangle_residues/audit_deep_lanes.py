from pathlib import Path
import sys,json,re,collections
p=Path(__file__).resolve().parent;cur=sys.argv[:]
sys.argv=['unused','854-2,854-3,854-4,839-2,839-3,839-4,839-5,839-6','none','flip','2','1'];import root_lanes as roots;import lift_lanes as L
sys.argv=cur;known={};targetids=set();liftdata={};positive={'flip':'flip','priced':'pricezero','qlut':'qlut','revzero':'revzero','signedY':'signedY','port':'port','track41':'track41','tightzero':'tightzero','ownerfirst':'ownerfirst','dict':'dict','degreemeet':'degreemeet','leanprice':'leanprice','indexprice':'indexprice','ylateprice':'ylateprice','mobiusprice':'mobiusprice','starline':'starline','jointmark':'jointmark','n41fixed':'n41fixed','atomhall':'atomhall','rareprice':'rareprice'}
positive['maskedrare']='maskedrare'
positive['switching']='switching'
positive['raregraph']='raregraph'
positive['ufmatching']='ufmatching'
positive['marksm5']='marksm5'
positive['walshphysical']='walshphysical'
positive['walshsplit']='walshsplit'
positive['walshaddress']='walshaddress'
from functools import lru_cache
@lru_cache(None)
def cachedcontrol(f):return f.read_text()
def check(r):
 id=r['outer'];key=r['root'];method=r['method'];c=positive[method];ctl=p/f'{c}-controls.log';assert ('PASS '+c+' recovered real witness')in cachedcontrol(ctl); 
 if method not in ('revzero','leanprice','indexprice','ylateprice','mobiusprice','starline','jointmark','n41fixed','atomhall','rareprice','maskedrare','switching','raregraph','ufmatching','marksm5','walshphysical','walshsplit','walshaddress'):assert '13 complete distance layers'in (p/'quotient-complete-cold-check.log').read_text()
 line=r['line'].split();name='r'+id.replace('-','x')+'v'+key[:15];assert line[:4]==['COMPLETE',name,r['verdict'],'P']and r['verdict']in('YES','NO')and int(line[8])==2;assert r['verdict']!='NO'or line[-2:]==['orientations','0'];k,h,a,b,c,d,e,y,z=roots.ts[id];T=10*c+4*d+12*e+12*y+20*z-35*k;P=5*b+8*d+4*e+9*y+10*z-(20*k+h);assert int(line[4])==P and int(line[6])==T and r['W']==T+d+e and k==13 and h==8
 if r['verdict']=='YES':raise RuntimeError('TRUE returned '+id+' '+r['genuine'])
 return id,key
def records(pattern):
 for f in p.glob(pattern):
  for l in f.read_text().splitlines():
   try:r=json.loads(l)
   except json.JSONDecodeError:continue
   yield r
for r in records('root-lanes-*.jsonl'):
 id,key=check(r);targetids.add(id);known[id,key]=r
for r in records('lift-lanes-*.jsonl'):
 id,key=check(r);targetids.add(id);liftdata[id,r['residue'],key]=r
byres=collections.defaultdict(list)
for (i,h,key),r in liftdata.items():byres[i,h].append((key,r))
allrootdata={};proof=[];rdone=set();ltall=ltok=0
for id in sorted(targetids):
 source=list(roots.subset(id));accepted=0;bydepth=collections.Counter();lstat=collections.Counter();usedroots=0
 for tgt in source:
  i,h,depth,s,params,P,T,W=tgt;assert i==id;allrootdata[id,h]=tgt
  if(id,h)in known:assert known[id,h]['mass']==W-3*depth;accepted+=1;bydepth[depth]+=1;rdone.add((id,h));continue
  if (id,h)not in byres:continue
  lifts=list(L.lifts(s,depth));allc=True;part=0
  for key,raw,c,v in lifts:
   r=liftdata.get((id,h,key));
   if r:assert list(c)==r['additions']and v==r['lift_orbit']and r['mass']==W;part+=1
   else:allc=False
  lstat['n']+=len(lifts);lstat['done']+=part
  if allc:accepted+=1;bydepth[depth]+=1;usedroots+=1;rdone.add((id,h))
 print('PRICE-ROOT',id,accepted,'/',len(source),'complete-by-extra-3',dict(bydepth),'via-lifts',usedroots,'partial/reconstructed lifts',dict(lstat));ltall+=lstat['n'];ltok+=lstat['done']
 if accepted==len(source):proof.append(f'COMPLETE {id} NO P {P} T {T} frames {1+len(source)} distinct-exhausted-price-roots {len(source)} via-lift-dissections {usedroots} orientations 0')
assert set(known)<=set(allrootdata)and all((i,r)in allrootdata for i,r,_ in liftdata)
# Also verify identities of lift rows when a direct root completed independently later.
for (i,h),items in byres.items():
 t=allrootdata[i,h];ex={key:(list(a),g)for key,raw,a,g in L.lifts(t[3],t[2])};
 for key,r in items:assert key in ex and ex[key]==(r['additions'],r['lift_orbit'])
if len(sys.argv)>1 and sys.argv[1]=='save':(p.parent/'native_layers/h8-price-lane-complete.log').write_text(''.join(l+'\n'for l in proof))
print('verified full seven-type suites',len(proof),'completed direct or reconstructed root targets',len(rdone),'individual lift proof keys',len(liftdata));print(*proof,sep='\n')

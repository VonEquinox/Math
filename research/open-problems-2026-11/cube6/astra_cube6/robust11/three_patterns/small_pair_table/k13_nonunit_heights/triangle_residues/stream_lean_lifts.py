"""Low-memory sequential native +3 dissection. At most one raw orbit and one active executable, no materialization of all jobs or futures; arbitrarily interrupted work makes no receipt."""
from pathlib import Path
import json,sys,time,itertools
import root_lanes as r,lift_lanes as L,stream_839 as S
p=r.p;sel=set(r.selectedids);file=p/('lift-lanes-'+r.prefix+'.jsonl')
assert ('PASS '+r.mode+' recovered real witness')in(p/(r.mode+'-controls.log')).read_text()
def get(typ):
 out=set()
 for f in p.glob(typ+'-lanes-*.jsonl'):
  with f.open()as inp:
   for l in inp:
    if not any('"' +id+'"' in l[:45] for id in sel):continue
    try:q=json.loads(l)
    except json.JSONDecodeError:continue
    if q['outer']in sel and q['verdict']=='NO':out.add((q['outer'],q['root'])if typ=='root'else(q['outer'],q['residue'],q['root']))
 return out
for sec in r.secs:
 rd=get('root');ld=get('lift');targets=sorted((j for j in r.all_targets()if j[2]and j[:2]not in rd),key=lambda a:(r.selectedids.index(a[0]),a[2],a[1]))
 print('start low-memory phase',sec,'unsettled roots',len(targets),'existing relevant lifts',len(ld),flush=True)
 with file.open('a',buffering=1)as o:
  for i,co,n,raw,shape,P,T,W in targets:
   N=U=J=0
   for key,rr,add,orb in L.lifts(raw,n):
    J+=1
    if(i,co,key)in ld:continue
    q=S.go((i,key,0,rr,shape,P,T,W,{'residue':co,'additions':list(add),'lift_orbit':orb}),sec)
    if q is None:U+=1;continue
    o.write(json.dumps(q,separators=(',',':'))+'\n');N+=1
    if q['verdict']=='YES':print(q,flush=True);raise SystemExit()
   print('root orbit',i,co[:8],'depth',n,'physical leaves',J,'new true NOs',N,'timed out',U,flush=True)

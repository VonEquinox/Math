"""Audit only already-existing cold Q4 receipts. No subprocess, no solver. May optionally set a UTC cutoff for genuinely new exact outputs; archived stamps are pinned by copied receipts."""
from pathlib import Path
from collections import defaultdict,Counter
from functools import cache
from datetime import datetime,timezone
import sys,hashlib,json,re
from run_m43_census import S,g
from audit_m43_word_partition import validate,sh
from m43_pairinc_modes import params,exe
@cache
def A(p,q):return [(a,b)for a in S(p)for b in S(q)if (p!=q or a>=b)and g(a)>=q*(q-1)and g(b)>=p*(p-1)]
def main(stamp=None):
 now=datetime.fromisoformat(stamp).timestamp()if stamp else datetime.now(timezone.utc).timestamp()
 W=Path.cwd();Archive=W/'frozen_published_word_partitions';Fresh=W/'rank8_m43_word_partitions'
 old=json.loads((W/'m43_1927_open_ids.json').read_bytes());ledger=json.loads((W/'rank8_m43_20261129_1927.json').read_bytes())
 base=sum(q['union_closed']for q in ledger['sizes'].values());assert base==39339 and sum(len(v) for v in old.values())==685
 assert all(sh((Archive/n/'proof.json').read_bytes())==h for n,h in ledger['word_partitions'].items())
 c={k:set(v)for k,v in old.items()};a=defaultdict(set);b=defaultdict(set)
 nsrc=W/'enumerate_rank8_43_hyphub43.cpp';head=re.findall(r'^// immutable-local-header ([^/ ]+\.hpp) ([0-9a-f]{64})$',nsrc.read_text(),re.M)
 assert len(head)==12 and all(sh((W/n).read_bytes())==h for n,h in head)
 for n in ('verified_atlas43_v2','verified_ordered43_ext5'):
  hv=re.findall(r'^// exact file SHA256 ([0-9a-f]{64})$',(W/(n+'_digest.hpp')).read_text(),re.M)[0]
  assert sh((W/'nmf_recovery_bin'/(n+'.bin')).read_bytes())==hv
 for p in sorted(Archive.glob('*_4337_*')):
  m=json.loads((p/'proof.json').read_bytes());n,q,i,L,H=(m[z]for z in ('p','q','raw','mod','depth'));key=f'{n}x{q}'
  assert m['generator']==exe(m['mode'])=='hyphub43' and m['orderEnv']==params(m['mode']) and sh(nsrc.read_bytes())==m['native_source_sha'] and m['node_limit']is None
  assert L==8 and H==4 and set(m['shards'])==set(map(str,range(L))) and len(A(n,q))==m['T'] and [list(z)for z in A(n,q)[i]]==m['degrees']
  seen=ct=0;pr=None
  for j in range(L):
   dat=(p/f'{j}.OK').read_bytes();s=dat.decode();assert sh(dat)==m['shards'][str(j)] and 'parityorbits 0 'in s
   h,v,x,y,t=map(int,re.search(r'prefix seen (\d+) visited (\d+) id (\d+) mod (\d+) degcases (\d+) all-shape conflict coloring: 0/0 remainder 0 0 tested, 0 remaining without peel, 0 remaining after one optional peel shapes 0 xor-signs \d+ tree nodes \d+ propagated complete \d+ terminal 0 shapes 0 parity \d+ merge \d+ elbow \d+ forest \d+ failed 0\n$',s).groups())
   assert(x,y,t)==(j,L,m['T'])and v==h//L+(j<h%L);pr=h if pr is None else pr;assert h==pr;ct+=v;seen+=int(re.search(r'visits (\d+)',s)[1])
  assert m['stats']==[seen,0,0,0,0,ct] and ct==pr==m['prefix_count']
  if i in c[key]:a[key].add(i)
 for p in sorted(Fresh.glob('*/proof.json')):
  if p.stat().st_mtime>now:continue
  m=json.loads(p.read_bytes());key=f'{max(m["p"],m["q"])}x{min(m["p"],m["q"])}';n,q=map(int,key.split('x'))
  h,kk,i=validate(p.parent,A,{key:{ab:i for i,ab in enumerate(A(n,q))}});assert key==kk
  if i in c[key]-a[key]:b[key].add(i)
 for k,q in ledger['sizes'].items():
  n=q['union_closed']+len(a[k])+len(b[k]);print(k,n,'/',q['after_thin'],'remain',q['after_thin']-n,'published late',sorted(a[k]),'cold replay',sorted(b[k]))
 complete=base+sum(map(len,a.values()))+sum(map(len,b.values()))
 print('PASS cold verification (already witnessed original 20:25 logical bound 39389; archive/cold availability separate):',complete,'/',40024,'remaining',40024-complete,'cutoff',stamp,flush=True)
if __name__=='__main__':main(*sys.argv[1:])

"""Index-checked union of actual integer EXHAUSTED branches. Never upgrades timeout lines; can be run mid-search."""
from pathlib import Path
import collections,re,json
p=Path(__file__).resolve().parent
def inp(fn):
 d=(p/fn).read_text().splitlines();n=int(d[0]);cols=[];v=[s for s in range(1,128)if s.bit_count()in(1,2,3)]
 for row in d[1:1+n]:
  z=list(map(int,row.split())); cols.append(sum((10,2,1)[s.bit_count()-1]for i,s in enumerate(v)if (z[10]>>i)&1))
 r=[]
 for row in d[n+2:]:
  g,k,m,*a=map(int,row.split());u,w,x=a[m:m+3];ts=a[m+3::2];r.append(((g,k,u,w),any(cols[t]!=60 for t in ts)))
 assert len(r)==int(d[n+1]);return r
raw=inp('p18-live.in');group=inp('p18-filtered.in');hard=inp('p18-hard-a.in');hardb=inp('p18-hard-b.in') if (p/'p18-hard-b.in').exists()else[];rays=collections.Counter()
for l in (p/'p18dual-rays.jsonl').read_text().splitlines():
 g,k,f,v,y,ks=json.loads(l);rays[g]+=len(ks)
allowed={k for k,x in group if not x};used={};seen=set()
for name,R in [('p18-box-c600k.log',raw),('p18-filter-box.log',group),('p18-joint-box.log',group),('p18-joint28.log',group),('p18-center-box.log',group),('p18-path4.log',group),('p18-joint-layer.log',hard),('p18-hard-unlimited.log',hard),('p18-joint49.log',hardb),('p18-label.log',hard)]:
 if not(p/name).exists():continue
 for s in (p/name).read_text().splitlines():
  z=re.fullmatch(r'(\d+) graph (\d+) profile (\d+) fail (\d+) (\d+) nodes (\d+)(?: signature leaves \d+| true-single/pair rows \d+ oriented \d+)? status EXHAUSTED',s)
  if not z:continue
  i,g,k,u,v,n=map(int,z.groups());key=(g,k,u,v);assert key==R[i][0]
  if key in allowed and key not in used:used[key]=(name,i,n)
nclose=0
for g in range(5):
 rr={x for x,v in raw if x[0]==g};pp={x for x,z in group if x[0]==g};aa={x for x in allowed if x[0]==g};nc=len(aa&used.keys());miss=len(aa)-nc
 nclose+=miss==0
 print('graph',g,'original eligible',rays[g]+len(rr),'integer ray',rays[g],'previous necessary fixes',len(rr)-len(pp),'additionally nonunit',len(pp)-len(aa),'required native',len(aa),'covered by actual EXHAUSTED logs',nc,'not covered',miss,'FULL'if not miss else'OPEN')
print('complete 18-cut missing graphs',nclose,'of 5; global D=2 not established by this check')
if nclose==5:
 (p/'p18-final-coverage.tsv').write_text('\n'.join(' '.join(map(str,(*k,*used[k])))for k in sorted(used))+'\n')

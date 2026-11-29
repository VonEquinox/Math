"""Ledger reconciliation; deliberately aborts on unfinished jobs instead of calling them infeasible. From this directory e.g. python -B audit_projected_families.py onecross 5 4. add --streams to verify every named gzip stream against all individual positive profile counts."""
from pathlib import Path
from ast import literal_eval
from collections import Counter
import sys,gzip,re
p=Path(__file__).resolve().parent
def audit(sf,rf,deep=False,old=False):
 ea=sorted({tuple(map(int,l.split()[11:]))for l in Path(str(rf)+'-orbits.txt').read_text().splitlines()if l.startswith('N ')})
 c=Path(str(sf)+('-mitm.in'if old or not sf.name.startswith('h')else'-compact.in'))
 ln=c.read_text().splitlines();n=len(ea);assert n>0 and int(ln[-n-1])==n and [tuple(map(int,l.split()))for l in ln[-n:]]==ea
 high=Path(str(sf)+('-upper.log'if old else'-projected.log')).read_text().splitlines()
 if not old:
  assert high[-1].startswith('COMPLETE ')
  K=int(high[-1].split()[1]);F=int(high[-1].split()[-1])
  o=Path(str(sf)+'-projected-orient.in');f=Path(str(sf)+'-projected-fibres.in')
  assert len(f.read_text().splitlines())==F and (o.stat().st_size>0)==(F>0)
  if F:
   end=Path(str(sf)+'-terminal.log').read_text().splitlines()[-1].split();assert 'native' in ' '.join(end).lower() and Path(str(sf)+'-terminal.true').stat().st_size==0
 else:assert not Path(str(sf)+'-orient.in').stat().st_size
 stats={};W=0
 for l in high:
  a=l.split()
  if a[0]!='profile':continue
  i=int(a[1]);assert i not in stats;stats[i]=int(a[3]);assert int(a[-1])==0 if old else int(a[-1])>=0
  if not old:W+=int(a[5])
 if not old:assert sum(stats.values())==K
 opts=[('-mitm.log','-surv.gz')]if old else[('-pcmitm.log','-pcsig.gz'),('-mitm.log','-sig.gz')]
 good=[]
 for le,ge in opts:
  log=Path(str(sf)+le);sig=Path(str(sf)+ge)
  if not(log.exists() and sig.exists()):continue
  ma=log.read_text().splitlines();d={}
  if len(ma)!=n:continue
  for i,l in enumerate(ma):
   a=l.split();assert a[:4]==['profile',str(i),'positive','objects']and tuple(map(int,a[4:11]))==ea[i]and a[-3:-1]==['lattice','survivors'];d[i]=int(a[-1])
  if {i:v for i,v in d.items()if v}!=stats:continue
  if deep:
   with gzip.open(sig,'rt')as f:q=Counter(int(l.split(' ',1)[0])for l in f)
   assert q=={i:v for i,v in d.items()if v}
  good.append(sig.name)
 assert good,(sf,stats)
 return n,sum(stats.values()),W
def report(title,dirs,ns,strict=True,old=False):
 n=a=x=m=0;missing=[]
 for v in ns:
  sr,rr=dirs;sf=p/sr/v;rf=p/rr/v
  try:z=audit(sf,rf,deep,old)
  except (FileNotFoundError,IndexError,AssertionError) as e:
   if strict:raise
   missing.append(v);continue
  n+=1;a+=z[0];x+=z[1];m+=z[2]
 print(title,'families',n,'/',len(ns),'excess profiles',a,'signed targets',x,'raw frame multiplicities',m,'positive native witnesses',0,'unfinished:',missing,flush=True)
deep='--streams'in sys.argv;loose='--partial'in sys.argv;args=[x for x in sys.argv[1:]if not x.startswith('--')]
if args[0]=='onecross':
 for hi in map(int,args[1:]or [5,4,3]):report('h='+str(hi)+' exact one crossing',('onecross_h345','onecross_h345'),[f'h{hi}s{j}'for j in range(8)],not loose)
elif args[0]=='h2double':report('h2 25 double (any singleton excess)',('h2double','h2double'),['f'+str(i)for i in range(5)],not loose,True)
else:
 key=args[0];rr={'h2zero':'h2zero','h2single':'h2single'}[key];sr={'h2zero':'h2fast','h2single':'h2singlefast'}[key];F=[literal_eval(l)for l in(p/rr/'families.txt').read_text().splitlines()];ids=[i for i,v in enumerate(F)if v[2]>0];assert set(ids)==set(map(int,(p/sr/'jobs.txt').read_text().split()));print('Shape families',len(F),'unconditionally empty by seven buckets',len(F)-len(ids));report('h=2 '+key,(sr,rr),['f'+str(i)for i in ids],not loose)

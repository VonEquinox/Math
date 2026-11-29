"""Audit strict complete m=3, missing graph K1,3 or P4; other three patterns must not be declared closed by this record."""
from pathlib import Path
import collections,json,re,sys,subprocess
p=Path(__file__).resolve().parent
r=subprocess.run([sys.executable,'-B',str(p/'check_near_dual.py'),'3',str(p/'p18dual')],check=True,text=True,capture_output=True);print(r.stdout.strip())
subprocess.run([sys.executable,'-B',str(p/'strip18.py')],check=True)
n=[]
for s in (p/'p18-filtered.tsv').read_text().splitlines():n.append(tuple(map(int,s.split())))
atlas=[]
for l in (p/'p18-live.in').read_text().splitlines()[1:]:
 d=l.split()
 if len(d)>=3 and d[0] in ('1','2') and d[2]=='3' and tuple(map(int,d[3:6])) in [(3,5,9),(3,5,10)]:atlas.append(tuple(map(int,d[:6])))
cs=collections.Counter()
for l in (p/'p18dual-rays.jsonl').read_text().splitlines():
 g,k,f,sel,y,keys=json.loads(l);cs[g]+=len(keys)
orig=collections.Counter(int(l.split()[0])for l in (p/'p18dual-live.tsv').read_text().splitlines())
for g,z,nam,ns in [(1,'p18-center-box.log','K1,3',539133),(2,'p18-path4.log','P4',1071666)]:
 here=[];s0=0;L=(p/z).read_text().splitlines()
 for l in L:
  h=re.fullmatch(r'(\d+) graph (\d+) profile (\d+) fail (\d+) (\d+) nodes (\d+)(?: signature leaves \d+)? status EXHAUSTED',l)
  if h:
   i,G,k,u,v,nn=map(int,h.groups());assert G==g and (G,k,u,v)==n[i];here.append(i);s0+=nn
 U={i for i,r in enumerate(n) if r[0]==g};assert U==set(here)and len(U)==len(here)
 assert s0==ns and L[-1]==f'TOTAL considered {len(U)} exact exclusions {len(U)} cap-open 0 visited {ns}'
 assert any(a[0]==g and a[3:]==((3,5,9)if g==1 else(3,5,10))for a in atlas)
 print('FULL cut18 missing',nam,'original',cs[g]+orig[g],'verified-ray cases',cs[g],'prior integer restrictions',orig[g]-len(U),'complete native branches',len(U),'nodes',ns)
print('PASS these two unrestricted marked-cut type templates; no claim here about the three other missing graphs or global D.')

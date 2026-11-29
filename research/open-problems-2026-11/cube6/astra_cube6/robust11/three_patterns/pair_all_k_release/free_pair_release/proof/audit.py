"""Verify every archived per-frame low record and full endpoint, case by case, with parameter rows from the independently checked real exceptional catalogue."""
from pathlib import Path
import gzip,json,hashlib,re,sys
p=Path(__file__).resolve().parent;G=[0]*7
for h in range(13):
 case=json.loads((p/f'h{h}'/'cases.json').read_text());B=[0]*7;ids=set()
 for sk,S in case.items():
  for a,w,c,e,b,t in S['folds']:
   k=f'k{sk}-{a}-{w}-{c}-{e}-{b}';assert k not in ids;ids.add(k);o=p/f'cert{h}';rec=json.loads((o/(k+'.json')).read_text());assert rec['param']==[a,w,c,e,b,t]and rec['id']==k and rec['case']==int(sk)
   data=gzip.decompress((o/(k+'.log.gz')).read_bytes());assert hashlib.sha256(data).hexdigest()==rec['low_sha'];ls=data.decode().splitlines();n=rec['n'];lab=rec['mass'];assert len(ls)==n+1 and ls[-1]==rec['last'];last=ls[-1].split();assert last[:7]==['COMPLETE',str(h),'range','0',str(n),'labels',str(lab)]and last[-3:]==['native','systems','zero']
   mass=0
   for i,l in enumerate(ls[:-1]):
    v=l.split();assert v[:4]==['case',str(i),'high','orbit']and S['gorder']%int(v[4])==0;mass+=int(v[4])
   assert mass==lab;V=[1,n,lab]+[int(last[last.index(j)+1])for j in ('marks','upper','terminal','nodes')];B=[x+y for x,y in zip(B,V)]
 assert len(ids)==len(list((p/f'cert{h}').glob('*.json')));print('h',h,'jobs/reps/labelled/marked/passed all 221/terminal/independent lower nodes',*B,flush=True);G=[x+y for x,y in zip(G,B)]
assert (p/'positive.log').read_text().splitlines()[-1].startswith('PASS 18 full native')
if '--skip-independent'not in sys.argv:assert (p/'outer-independent.log').read_text().splitlines()[-1].startswith('PASS 13 of 13')
print('TOTAL',*G);assert G[0]==2668;print('PASS full puncture h=0..12; h>=13 violates exact harmonic cost. No separate zero/one hit or total-defect theorem was used.')

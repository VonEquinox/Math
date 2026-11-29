"""Bundle or check a fixed cut graph via a small number of increasingly precise labelled-orbit relaxations. Original frequency IDs, the actual graph, and every piece of integer proof must agree. Each negative is counted ONCE, never inferred from pass or exit status."""
from pathlib import Path
import gzip,json,sys,tempfile,os,subprocess
from seven19_fast_cert_audit import get,run
P=Path(__file__).resolve().parent;C=P/'certificate_examples'
def arc(g):return C/f'seven19_p5_g{g}_stages.json.gz'
def verify(g,files):
 J=json.load(gzip.open(arc(g),'rt'));assert J['graph']==g;cov=set();P0=None;rs=J['records'];assert len(rs)==len(files)
 with tempfile.TemporaryDirectory()as temp:
  for n,((ids,flags,trees),f)in enumerate(zip(rs,files)):
   D=get(f);assert D['graph']==g
   if n==0:P0=D['profiles'];assert ids==list(range(6414))
   assert D['profiles']==[P0[i]for i in ids];k0=set(map(int,trees));cur={ids[k]for k in k0};assert not cov&cur;cov|=cur;q=Path(temp)/f't{n}.gz'
   with gzip.open(q,'wt')as h:json.dump(trees,h,separators=(',',':'))
   run(f,q,set(range(len(ids)))-k0)
 assert cov==set(range(6414));print('PASS',g,'6414 ORIGINAL spectra; complete verified integer disjunction',flush=True)
def archive(g,config):
 A=json.load(open(config));cov=set();R=[];ff=[]
 for dr,j,ip,flags,dirs in A:
  dr=Path(dr);f=dr/j;ff.append(f);ids=list(range(6414))if ip=='-'else json.loads((dr/ip).read_text());D=get(f);assert D['graph']==g and len(ids)==len(D['profiles']);T={}
  for k,old in enumerate(ids):
   if old in cov:continue
   for ds in dirs:
    q=dr/ds/f'case{k:04d}.json'
    if not q.exists():continue
    a=json.loads(q.read_text())
    if a['st']=='NO':T[k]=a['tree'];cov.add(old);break
  R.append((ids,flags,T))
 print('PROFILES BY GRADE',[len(z[2])for z in R], 'UNCLOSED',sorted(set(range(6414))-cov),flush=True)
 if len(cov)!=6414:return False
 with gzip.open(arc(g),'wt',compresslevel=8)as q:json.dump(dict(graph=g,records=R),q,separators=(',',':'))
 verify(g,ff);return True
def regenerate(g,dest,tab,spec,env):
 cmd0=dict(env);J=json.load(gzip.open(arc(g),'rt'));L=Path(spec).read_text().splitlines();fs=[]
 for k,(ids,flags,_) in enumerate(J['records']):
  dd=Path(dest);f=dd/(f'g{g}.json'if k==0 else f'g{g}-s{k}.json');fs.append(f);t=Path(spec)if k==0 else dd/f'g{g}-s{k}.spectra'
  if k:t.write_text(''.join(L[u]+'\n'for u in ids))
  ee={**cmd0,**flags,'SEVEN_PACKED_ONLY':'1'}
  if not f.exists():subprocess.run([sys.executable,P/'seven19_graph4_collect.py',str(g),tab,t,f],env=ee,check=True)
 verify(g,fs)
if __name__=='__main__':archive(int(sys.argv[2]),sys.argv[3])if sys.argv[1]=='--pack'else verify(int(sys.argv[1]),sys.argv[2:])

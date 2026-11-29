"""Complete 7D graph replay with a preliminary native per-signature integer price. We never import a maximum from an LP/search output. All maxima are regenerated from all 1490 relevant Cramer orbits (plus the cut-preserving wedge when appropriate). Nonnegative prices remove impossible spectra and give safe per-orientation minima in the remaining spectra."""
from pathlib import Path
import gzip,json,tempfile,sys,os,subprocess
from seven19_fast_cert_audit import get,run
from seven19_native_price_spectra import run as raw
P=Path(__file__).resolve().parent;C=P/'certificate_examples'
def arc(g):return C/f'seven19_p5_g{g}_pointprices.json.gz'
def compile_(dst):
 e=Path(dst)/'native-marginal';subprocess.run(['c++','-O3','-std=c++17',P/'seven19_native_price_spectra.cpp','-o',e],check=True);return str(e)
def ap(c):
 e,h=c.split('|');return [list(map(int,e.split())),[list(map(int,z.split(':')))for z in h.split()]]
def test(g,tab,spec,files,ds,gen=None):
 jj=json.load(gzip.open(arc(g),'rt'));L=Path(spec).read_text().splitlines();P0=list(map(ap,L));assert len(L)==6414
 with tempfile.TemporaryDirectory()as d:
  d=Path(d);src=d/'prices';src.write_text(json.dumps(dict(g=g,weights=jj['W'],final_integer=True)));scan=Path(ds);scan.mkdir(exist_ok=True,parents=True);raw(g,tab,spec,src,scan,compile_(d));a=json.loads((scan/'proof').read_text());assert jj['valid']==a['ids']and jj['W']==a['weights'];cov=set(range(len(L)))-set(a['ids']);print('PASS first integral option envelope:',len(cov),'discarded,',len(a['ids']),'retained',flush=True)
  for ti,(ids,env,T)in enumerate(jj['tiers']):
   assert len(ids)==len(set(ids))and set(ids)<=set(a['ids']);op=Path(files[ti])
   if gen:
    sd=Path(gen[0])/f'g{g}-{ti}.spectra';sd.write_text(''.join(L[i]+'\n'for i in ids));ee={**gen[1],**env,'SEVEN_PACKED_ONLY':'1','SEVEN_GROUP_PRICE':str(scan/'proof')}
    if not op.exists():subprocess.run([sys.executable,P/'seven19_graph4_collect.py',str(g),tab,sd,op],env=ee,check=True)
   J=get(op);assert J['graph']==g and J['profiles']==[P0[k]for k in ids];cur={ids[int(i)]for i in T};assert not cov&cur;cov|=cur
   pf=d/f'pc{ti}.gz'
   with gzip.open(pf,'wt')as f:json.dump(T,f)
   del J
   # The independent verifier exits after each tier so large working arrays are released.
   subprocess.run([sys.executable,P/'seven19_fast_cert_audit.py','--subset',op,pf],check=True)
  if 'native' in jj:
   flags,ids,R=jj['native'];assert len(ids)==len(set(ids))and set(ids)<=set(a['ids'])and set(map(int,R))==set(ids)and not cov&set(ids);op=Path(files[-1]);
   if gen:
    sd=Path(gen[0])/f'g{g}-native.spectra';sd.write_text(''.join(L[i]+'\n'for i in ids));ee={**gen[1],**flags,'SEVEN_PACKED_ONLY':'1','SEVEN_GROUP_PRICE':str(scan/'proof')}
    if not op.exists():subprocess.run([sys.executable,P/'seven19_graph4_collect.py',str(g),tab,sd,op],env=ee,check=True)
   J=get(op);assert J['graph']==g and J['profiles']==[P0[k]for k in ids]and len(J['layers'])==127
   from seven19_native_terminal import replay
   replay(op,tab,ids,R,d);cov.update(ids)
  assert len(cov)==len(L);print('PASS',g,'all 6414 original spectra via independent marginal pricing and exact labelled integer trees',flush=True)
def pack(g,rr):
 rr=Path(rr);base=rr/f'price-{g}';a=json.loads((base/'proof').read_text());R=[];files=[];possible=set(a['ids']);cov=set()
 for path,flags in [(base,{}),(rr/f'h{g}',{'SEVEN_MORE_SIX_GRAPH':'1'}),(rr/f'k{g}',{'SEVEN_MORE_SIX_GRAPH':'1','SEVEN_MARKED_LABELS':'034'}),(rr/f'z{g}',{'SEVEN_MORE_SIX_GRAPH':'1','SEVEN_MATCH_PERSIST':'1','SEVEN_MARKED_LABELS':'13'})]:
  if not (path/'deep.json').is_file():continue
  ids=json.loads((path/'ids').read_text());T={};J=get(path/'deep.json');O=J['options']
  for k,old in enumerate(ids):
   if old in cov:continue
   for dr in ['cases','long','last']:
    f=path/dr/f'case{k:04d}.json'
    if f.exists():
     z=json.loads(f.read_text())
     if z['st']=='NO':T[k]=(['empty']if any(not len(O[str(i)])for i,n in J['profiles'][k][1])else z['tree']);cov.add(old);break
  if T:R.append((ids,flags,T));files.append(path/'deep.json')
 print('grade sizes including first price',6414-len(possible),[len(t)for i,e,t in R],'remaining',sorted(possible-cov),flush=True)
 doc=dict(W=a['weights'],valid=a['ids'],tiers=R)
 if cov!=possible:
  nf=rr/f'native-specs-{g}.json'
  if not nf.exists():return False
  N=json.loads(nf.read_text());flags,ids,records=N;assert set(ids)==set(map(int,records))==possible-cov;doc['native']=N;files.append(rr/f'z{g}'/'deep.json')
 with gzip.open(arc(g),'wt',compresslevel=9)as f:json.dump(doc,f,separators=(',',':'))
 test(g,rr/'base/walsh-q',rr/'p5',files,rr/f'cold-price-{g}');return True
def regenerate(g,dest,tab,spec,env):
 j=json.load(gzip.open(arc(g),'rt'));fs=[Path(dest)/f'g{g}-p{i}.json'for i in range(len(j['tiers']))]
 if 'native'in j:fs.append(Path(dest)/f'g{g}-native.json')
 test(g,tab,spec,fs,Path(dest)/f'rawprice{g}',(dest,env))
if __name__=='__main__':pack(int(sys.argv[1]),sys.argv[2])

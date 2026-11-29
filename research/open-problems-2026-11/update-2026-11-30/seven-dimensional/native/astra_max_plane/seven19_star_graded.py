"""All 6414 star-five profiles: cold verification across a hierarchy of graph-stabilizer refinements. The incidence constraints become stricter; no invariant solution is assumed. Re-read the identical original Walsh signature at each local index. Direct reduced prices and complete integer splits in four grades."""
from pathlib import Path
import sys,json,gzip,tempfile
from seven19_fast_cert_audit import get,run
P=Path(__file__).resolve().parent;C=P/'certificate_examples'/'seven19_p5_g220332032_grades.json.gz'
def stageids(folder):
 r=Path(folder);t=r/'tstar';h=r/'h220332032';x=r/'t220332032';ids=lambda p:list(map(int,p.read_text().strip('[]\n ').replace(',',' ').split()))
 return [[list(range(6414)),r/'g220332032.json',r/'g220332032'],[ids(h/'ids'),h/'extra.json',h/'cases'],[ids(x/'ids'),x/'m2.json',x/'m2'],[ids(t/'ids'),t/'m23.json',t/'s23']]
def archive(root):
 stages=stageids(root);R=[];covered=set()
 for ix,jf,dir in stages:
  T={}
  for k,o in enumerate(ix):
   if o in covered:continue
   f=dir/f'case{k:04d}.json'
   if not f.exists():continue
   j=json.load(open(f))
   if j['st']=='NO':T[str(k)]=j['tree'];covered.add(o)
  R.append([ix,T])
 assert covered==set(range(6414));print('stored proof grade counts',[len(t)for ids,t in R],flush=True)
 with gzip.open(C,'wt',compresslevel=9)as f:json.dump(R,f,separators=(',',':'))
 return [r[1]for r in stages]
def audit(files):
 R=json.load(gzip.open(C,'rt'));assert len(R)==len(files)==4;J0=get(files[0])['profiles'];covered=set()
 with tempfile.TemporaryDirectory()as d:
  for j,((ix,T),file)in enumerate(zip(R,files)):
   J=get(file);assert list(J['profiles'])==[J0[k]for k in ix]
   assert len(ix)==len(set(ix));now={ix[int(i)]for i in T};assert not now&covered;covered|=now
   f=Path(d)/f'p{j}.gz'
   with gzip.open(f,'wt')as w:json.dump(T,w)
   run(file,f,set(range(len(ix)))-set(map(int,T)))
 assert covered==set(range(6414));print('PASS all 6414 labelled spectral strata for the entire seven-dimensional star-five graph; not a symmetry conjecture',flush=True)
if __name__=='__main__':
 if sys.argv[1]=='--pack':audit(archive(sys.argv[2]))
 else:audit(sys.argv[1:])

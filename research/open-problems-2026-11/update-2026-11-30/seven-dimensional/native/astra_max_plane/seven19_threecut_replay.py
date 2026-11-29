"""Three-cut branch for f(7,7), complete native eight-label tower for each of the four three-edge graph isomorphism types. Only use a branch as closed when all 51 output files are NO (no cap-open); a planted YES is replayed geometrically."""
from pathlib import Path
import os,subprocess,sys,numpy as np
P=Path(__file__).resolve().parent;S=P.parent/'astra_cube6/small'
def main(w,graphs):
 w.mkdir(parents=True,exist_ok=True);env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1');env.pop('SEVEN_CHAIN_STOP',None)
 def exe(q,src):
  ex=w/q
  if not ex.exists()or not ex.stat().st_size or ex.stat().st_mtime<src.stat().st_mtime:
   sp=w/(q+'.cpp');inc='\n'.join('#include <'+h+'>'for h in 'algorithm array vector map set unordered_map unordered_set iostream fstream numeric cstdint cstdlib cstring cmath stdexcept tuple utility string cassert sstream functional limits queue bitset climits iterator chrono'.split());sp.write_text(src.read_text().replace('#include <bits/stdc++.h>',inc).replace('#include<bits/stdc++.h>',inc));subprocess.run(['c++','-std=c++17','-O2',sp,'-o',ex],check=True)
  return ex
 def cmd(args,fd=None):return subprocess.run(list(map(str,args)),cwd=w,env=env,stdout=fd,check=True)
 catalog=P/'seven_augmented_orbits.tsv';cmd([exe('cramer',P/'seven19_cramer_catalog.cpp'),catalog]);charge=w/'charge';env['SEVEN_CHARGE_PATH']=str(charge)
 if not charge.exists():
  with charge.open('w')as f:cmd([exe('chargeexe',P/'seven_projected_charge.cpp'),catalog,S/'classes.txt'],f)
 tbl=w/'tables';pr=w/'spectra'
 if not tbl.exists():cmd([sys.executable,P/'seven19_walsh_tables.py',tbl])
 with pr.open('w')as f:cmd([exe('walsh',P/'seven19_walsh_fast.cpp'),'3',tbl],f)
 assert len(pr.read_text().splitlines())==51
 raw=w/'fast-source.cpp';cmd([sys.executable,P/'seven19_chain_fast.py',raw]);ex=exe('chain',raw);env['SEVEN_CHAIN_EXE']=str(ex)
 packs=w/'packs';gs=graphs or [5373952,184549376,201588736,218103808]
 for g in gs:
  cmd([sys.executable,P/'seven19_p3_packs.py',g,tbl,pr,packs])
  # Genuine positive control on all 127 native points, synthetic demands determined by a planted multiset of actual normals. The cut/transfer conditions in the target are not imposed on this artificial test.
  J=np.load(packs/'type00'/f'g{g}.npz');q=np.asarray(J['v'][:25]);X=np.array([[(s>>i)&1 for i in range(8)]for s in range(1,128)]);A=X@q[:,1:].T==q[:,0];ns=min(5,len(q));D=A[:,:ns].sum(axis=1);test=w/'test';keys=sorted({(int(v[0]),*sorted(map(int,v[1:])))for v in q})
  with test.open('w')as fd:
   print(g,ns,len(q),0,len(keys),file=fd);print(*range(8),file=fd);print(*D,file=fd);print('',file=fd);print(*[-1]*len(keys),file=fd)
   for i,v in enumerate(q):
    m=sum(1<<j for j,b in enumerate(A[:,i])if b);print(i,1,keys.index((int(v[0]),*sorted(map(int,v[1:])))),*v,m%(1<<64),m>>64,file=fd)
  z=subprocess.run([ex,test,'900000','50000000'],capture_output=True,text=True,env=env,check=True);ids=list(map(int,next(l for l in z.stdout.splitlines()if l.startswith('YES ')).split()[1:]));assert len(ids)==ns and len(set(ids))==ns and min(A[:,ids].sum(axis=1)-D)>=0
  # An existing certificate directory is safe only when independently trusted; fresh default requested in proof text.
  dst=w/('result-'+str(g));cmd([sys.executable,P/'seven19_native_typed.py',packs,dst,g,'50000000']);fs=list(dst.glob('type*.log'));assert len(fs)==51
  for f in fs:assert 'NO'in f.read_text().split()and 'OPEN'not in f.read_text().split()and'YES'not in f.read_text().split(),f
  print('PASS complete real native graph',g,51,'strata',flush=True)
if __name__=='__main__':main(Path(sys.argv[1]).resolve(),list(map(int,sys.argv[2:])))

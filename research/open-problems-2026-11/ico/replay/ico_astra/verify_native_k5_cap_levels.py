"""Cold check all archived proofs on or above a chosen saturation level. Run verify_native_k5_cap_atlas.py first to reproduce the determinant and orbit ledger from native data. Optional disjoint shards (minimum, shard, modulus, maximum) can run independently to control time."""
from pathlib import Path
import tempfile,sys,subprocess,json,hashlib,gzip,shutil,math
from collections import Counter
h=Path(__file__).resolve().parent;t=h/'nativeGraph';Q=list(map(int,sys.argv[1:]))+[0,1,12];low=Q[0];s=(int(sys.argv[2]) if len(sys.argv)>2 else 0);n=(int(sys.argv[3]) if len(sys.argv)>3 else 1);hi=int(sys.argv[4])if len(sys.argv)>4 else 12
assert 0<=s<n and 0<=low<=hi<=12;S=[(i,u)for i,u in json.load((t/'K5capOrbits.json').open())['orbits']if low<=i.bit_count()<=hi];assert len(set.union(*(set(u)for _,u in S)))==sum(math.comb(12,k)for k in range(low,hi+1));total=Counter()
with tempfile.TemporaryDirectory(prefix='K5cap-cold')as d:
 d=Path(d);maker=d/'make';check=d/'check';f=d/'f';pr=d/'pr';subprocess.run(['g++','-std=c++17','-O2',h/'native_graph_k5_case_solver.cpp','-o',maker],check=True);subprocess.run(['cc','-O2',h.parent/'ico_mining/external/Cadical/test/cnf/drat-trim.c','-o',check],check=True)
 for j,(i,u)in enumerate(S):
  if j%n!=s:continue
  z=json.load((t/'cases'/f'{i}.pass').open());blob=t/'cases'/f'{i}.drat.gz';assert z['size']==len(u)and i==z['i']and hashlib.sha256(blob.read_bytes()).hexdigest()==z['proof'];subprocess.run([maker,t/'K5pairAtlas.dat',str(i),f],check=True,stdout=subprocess.DEVNULL);assert hashlib.sha256(f.read_bytes()).hexdigest()==z['h']
  with gzip.open(blob,'rb')as a,pr.open('wb')as b:shutil.copyfileobj(a,b)
  a=subprocess.run([check,f,pr],capture_output=True,text=True,check=True);assert 's VERIFIED'in a.stdout;total[i.bit_count()]+=len(u);print('cold exact native proof PASS',i,'covering',len(u),'status assignments',flush=True)
print('PASS COMPLETE specified shard',s,n,'of',len(S),'orbits, exact physical raw by cap',dict(sorted(total.items())),flush=True)
